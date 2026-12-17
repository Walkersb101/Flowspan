#include "flip/chimera_peer.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <stdexcept>

#include "../chimera_internal.hpp"

namespace flip {
namespace {

std::vector<float> swap_floats(sim::sync::Exchange &exchange,
                               sim::sync::Stage stage,
                               const std::vector<float> &outgoing,
                               std::size_t expected_incoming) {
  std::vector<std::byte> raw_in;
  const auto out_bytes = std::as_bytes(std::span<const float>(outgoing));
  exchange.swap(stage, out_bytes, raw_in);
  if (raw_in.size() != expected_incoming * sizeof(float))
    throw std::runtime_error("Unexpected Chimera exchange payload size");
  std::vector<float> result(expected_incoming);
  if (!result.empty()) std::memcpy(result.data(), raw_in.data(), raw_in.size());
  return result;
}

}  // namespace

ChimeraPeer::ChimeraPeer(int rank, ChimeraDomainSpec local_spec,
                         ChimeraDomainSpec partner_spec,
                         sim::sync::Exchange &exchange, ChimeraOptions options)
    : rank_(rank),
      local_spec_(local_spec),
      partner_spec_(partner_spec),
      exchange_(exchange),
      options_(options),
      sim_(local_spec.lattice) {
  if (rank_ != 0 && rank_ != 1)
    throw std::invalid_argument("ChimeraPeer rank must be 0 or 1");
  if (local_spec_.substeps_per_window <= 0 ||
      partner_spec_.substeps_per_window <= 0)
    throw std::invalid_argument("Substeps per window must be positive");
  if (options_.max_iterations <= 0)
    throw std::invalid_argument("Max iterations must be positive");
  if (!std::isfinite(options_.relaxation) || options_.relaxation <= 0.0f ||
      options_.relaxation > 1.0f)
    throw std::invalid_argument("Relaxation must be in (0, 1]");
  sim_.flip_ratio = options_.flip_ratio;
  build_static_overlap();
}

bool ChimeraPeer::owns_world_point(std::array<float, 3> world_pos) const {
  const auto in_local = chimera_detail::inside_box(
      local_spec_, local_spec_.transform.point_to_local(world_pos));
  if (!in_local) return false;
  if (rank_ == 0) return true;
  return !chimera_detail::inside_box(
      partner_spec_, partner_spec_.transform.point_to_local(world_pos));
}

void ChimeraPeer::build_static_overlap() {
  auto mine = chimera_detail::build_boundary_cache(local_spec_, partner_spec_);
  my_fringes_ = std::move(mine.fringes);
  solid_wall_indices_ = std::move(mine.solid_wall_indices);
  partner_fringes_ =
      chimera_detail::build_boundary_cache(partner_spec_, local_spec_).fringes;
}

bool ChimeraPeer::add_world_particle(std::array<float, 3> world_position,
                                     std::array<float, 3> world_velocity) {
  if (!owns_world_point(world_position)) return false;
  const auto local_pos = local_spec_.transform.point_to_local(world_position);
  const auto local_vel = local_spec_.transform.vector_to_local(world_velocity);
  chimera_detail::append_particle(sim_.particles, local_pos, local_vel);
  return true;
}

void ChimeraPeer::seed_block_from_rank(int source_rank,
                                       std::array<float, 3> local_origin,
                                       std::array<float, 3> local_size,
                                       std::array<int, 3> samples,
                                       std::array<float, 3> world_velocity) {
  const auto &source_spec =
      (source_rank == rank_) ? local_spec_ : partner_spec_;
  for (int k = 0; k < samples[2]; ++k) {
    for (int j = 0; j < samples[1]; ++j) {
      for (int i = 0; i < samples[0]; ++i) {
        const std::array<float, 3> local_pos{
            local_origin[0] +
                (float(i) + 0.5f) / float(samples[0]) * local_size[0],
            local_origin[1] +
                (float(j) + 0.5f) / float(samples[1]) * local_size[1],
            local_origin[2] +
                (float(k) + 0.5f) / float(samples[2]) * local_size[2],
        };
        const auto world_pos = source_spec.transform.point_to_world(local_pos);
        add_world_particle(world_pos, world_velocity);
      }
    }
  }
}

ChimeraPeer::Snapshot ChimeraPeer::capture_snapshot() const {
  return {sim_.particles, sim_.grid.velocity, sim_.grid.previous,
          sim_.grid.pressure, sim_.grid.cell_types};
}

void ChimeraPeer::restore_snapshot(const Snapshot &snapshot) {
  sim_.particles = snapshot.particles;
  sim_.grid.velocity.u.values = snapshot.velocity.u.values;
  sim_.grid.velocity.v.values = snapshot.velocity.v.values;
  sim_.grid.velocity.w.values = snapshot.velocity.w.values;
  sim_.grid.previous.u.values = snapshot.previous.u.values;
  sim_.grid.previous.v.values = snapshot.previous.v.values;
  sim_.grid.previous.w.values = snapshot.previous.w.values;
  sim_.grid.pressure.values = snapshot.pressure.values;
  sim_.grid.cell_types = snapshot.cell_types;
}

std::vector<float> ChimeraPeer::sample_partner_fringe_velocities() const {
  std::vector<float> result(partner_fringes_.size(), 0.0f);
  for (std::size_t f = 0; f < partner_fringes_.size(); ++f) {
    const auto &face = partner_fringes_[f];
    const auto local_v = chimera_detail::sample_staggered_local(
        sim_.grid.velocity, face.partner_local_position);
    const auto world_v = local_spec_.transform.vector_to_world(local_v);
    const auto partner_v = partner_spec_.transform.vector_to_local(world_v);
    result[f] = partner_v[face.axis];
  }
  return result;
}

std::vector<float> ChimeraPeer::sample_partner_fringe_pressures() const {
  std::vector<float> result(partner_fringes_.size(), 0.0f);
  for (std::size_t f = 0; f < partner_fringes_.size(); ++f) {
    result[f] = chimera_detail::sample_cell_centered_local(
        sim_.grid.pressure, partner_fringes_[f].partner_local_position);
  }
  return result;
}

ChimeraPeerWindowStats ChimeraPeer::step_window(float window_dt) {
  if (!std::isfinite(window_dt) || window_dt <= 0.0f)
    throw std::invalid_argument("Window timestep must be positive");

  const Snapshot start = capture_snapshot();
  auto fringe_start =
      swap_floats(exchange_, sim::sync::Stage::velocity,
                  sample_partner_fringe_velocities(), my_fringes_.size());
  auto pressure_start =
      swap_floats(exchange_, sim::sync::Stage::pressure,
                  sample_partner_fringe_pressures(), my_fringes_.size());
  auto fringe_end = fringe_start;
  auto pressure_end = pressure_start;

  ChimeraPeerWindowStats stats;
  Particles exited_to_partner;
  const int substeps = local_spec_.substeps_per_window;
  const float dt = window_dt / float(substeps);
  std::vector<float> substep_v(my_fringes_.size(), 0.0f);
  std::vector<float> substep_p(my_fringes_.size(), 0.0f);
  std::vector<BoundaryPressureBC> dirichlet_scratch;
  const chimera_detail::BoundaryCache boundary{my_fringes_,
                                               solid_wall_indices_};

  const std::array<ChimeraDomainSpec, 2> pair_specs{local_spec_, partner_spec_};
  for (int iter = 0; iter < options_.max_iterations; ++iter) {
    restore_snapshot(start);
    exited_to_partner = Particles{};
    for (int s = 0; s < substeps; ++s) {
      const float alpha = float(s + 1) / float(substeps);
      for (std::size_t f = 0; f < my_fringes_.size(); ++f) {
        substep_v[f] =
            fringe_start[f] + alpha * (fringe_end[f] - fringe_start[f]);
        substep_p[f] =
            pressure_start[f] + alpha * (pressure_end[f] - pressure_start[f]);
      }
      chimera_detail::run_chimera_substep(
          sim_, pair_specs, 0, options_, boundary, dt, iter > 0 || s > 0,
          substep_v, substep_p, exited_to_partner, dirichlet_scratch);
    }

    const auto latest_v =
        swap_floats(exchange_, sim::sync::Stage::velocity,
                    sample_partner_fringe_velocities(), my_fringes_.size());
    const auto latest_p =
        swap_floats(exchange_, sim::sync::Stage::pressure,
                    sample_partner_fringe_pressures(), my_fringes_.size());
    const float omega = (iter == 0) ? 1.0f : options_.relaxation;
    float local_du = 0.0f, local_dp = 0.0f;
    for (std::size_t f = 0; f < my_fringes_.size(); ++f) {
      local_du = std::max(local_du, std::abs(latest_v[f] - fringe_end[f]));
      fringe_end[f] += omega * (latest_v[f] - fringe_end[f]);
      local_dp = std::max(local_dp, std::abs(latest_p[f] - pressure_end[f]));
      pressure_end[f] += omega * (latest_p[f] - pressure_end[f]);
    }

    const auto peer_metrics = swap_floats(
        exchange_, sim::sync::Stage::convergence, {local_du, local_dp},
        chimera_detail::convergence_metric_count);
    stats.iterations = iter + 1;
    stats.max_fringe_velocity_change = std::max(local_du, peer_metrics[0]);
    stats.max_fringe_pressure_jump = std::max(local_dp, peer_metrics[1]);
    if (iter > 0 &&
        stats.max_fringe_velocity_change <= options_.velocity_tolerance &&
        stats.max_fringe_pressure_jump <= options_.pressure_tolerance) {
      stats.converged = true;
      break;
    }
  }

  std::vector<float> outgoing_markers;
  const auto pack_world = [&](std::array<float, 3> local_pos,
                              std::array<float, 3> local_vel) {
    const auto wp = local_spec_.transform.point_to_world(local_pos);
    const auto wv = local_spec_.transform.vector_to_world(local_vel);
    outgoing_markers.insert(outgoing_markers.end(),
                            {wp[0], wp[1], wp[2], wv[0], wv[1], wv[2]});
  };
  for (std::size_t p = 0; p < exited_to_partner.size(); ++p) {
    pack_world({exited_to_partner.x[p], exited_to_partner.y[p],
                exited_to_partner.z[p]},
               {exited_to_partner.vx[p], exited_to_partner.vy[p],
                exited_to_partner.vz[p]});
  }
  Particles kept;
  for (std::size_t p = 0; p < sim_.particles.size(); ++p) {
    const std::array<float, 3> lp{sim_.particles.x[p], sim_.particles.y[p],
                                  sim_.particles.z[p]};
    const std::array<float, 3> lv{sim_.particles.vx[p], sim_.particles.vy[p],
                                  sim_.particles.vz[p]};
    const auto wp = local_spec_.transform.point_to_world(lp);
    if (!owns_world_point(wp) &&
        chimera_detail::inside_box(
            partner_spec_, partner_spec_.transform.point_to_local(wp))) {
      pack_world(lp, lv);
      continue;
    }
    chimera_detail::append_particle(kept, lp, lv);
  }
  sim_.particles = std::move(kept);
  stats.markers_sent =
      outgoing_markers.size() / chimera_detail::marker_packet_floats;

  std::vector<std::byte> raw_in;
  exchange_.swap(sim::sync::Stage::migration,
                 std::as_bytes(std::span<const float>(outgoing_markers)),
                 raw_in);
  const std::size_t marker_bytes =
      chimera_detail::marker_packet_floats * sizeof(float);
  if (raw_in.size() % marker_bytes != 0)
    throw std::runtime_error("Malformed Chimera marker migration payload");
  const std::size_t received = raw_in.size() / marker_bytes;
  std::vector<float> incoming_markers(received *
                                      chimera_detail::marker_packet_floats);
  if (!incoming_markers.empty())
    std::memcpy(incoming_markers.data(), raw_in.data(), raw_in.size());
  const auto &lat = local_spec_.lattice;
  const float eps = chimera_detail::handoff_clamp_epsilon_cells * lat.spacing;
  for (std::size_t m = 0; m < received; ++m) {
    const std::size_t base = m * chimera_detail::marker_packet_floats;
    const std::array<float, 3> wp{incoming_markers[base + 0],
                                  incoming_markers[base + 1],
                                  incoming_markers[base + 2]};
    const std::array<float, 3> wv{incoming_markers[base + 3],
                                  incoming_markers[base + 4],
                                  incoming_markers[base + 5]};
    auto lp = local_spec_.transform.point_to_local(wp);
    lp[0] = std::clamp(lp[0], lat.origin[0] + eps,
                       lat.origin[0] + lat.nx * lat.spacing - eps);
    lp[1] = std::clamp(lp[1], lat.origin[1] + eps,
                       lat.origin[1] + lat.ny * lat.spacing - eps);
    lp[2] = std::clamp(lp[2], lat.origin[2] + eps,
                       lat.origin[2] + lat.nz * lat.spacing - eps);
    const auto lv = local_spec_.transform.vector_to_local(wv);
    chimera_detail::append_particle(sim_.particles, lp, lv);
  }
  stats.markers_received = received;
  stats.max_abs_divergence = sim_.diagnostics().max_abs_divergence;
  return stats;
}

}  // namespace flip
