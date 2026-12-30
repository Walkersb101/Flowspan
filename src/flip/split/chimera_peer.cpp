#include "flip/chimera_peer.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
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

std::vector<ChimeraDomainSpec> make_two_rank_specs(
    int rank, const ChimeraDomainSpec &local_spec,
    const ChimeraDomainSpec &partner_spec) {
  if (rank == 0) return {local_spec, partner_spec};
  return {partner_spec, local_spec};
}

std::vector<sim::sync::Exchange *> make_two_rank_exchanges(
    int rank, sim::sync::Exchange &exchange) {
  if (rank == 0) return {nullptr, &exchange};
  return {&exchange, nullptr};
}

}  // namespace

ChimeraPeer::ChimeraPeer(int rank, std::vector<ChimeraDomainSpec> all_specs,
                         std::vector<sim::sync::Exchange *> peer_exchanges,
                         ChimeraOptions options)
    : rank_(rank),
      all_specs_(std::move(all_specs)),
      peer_exchanges_(std::move(peer_exchanges)),
      options_(options),
      sim_(all_specs_.at(rank).lattice) {
  if (rank_ < 0 || rank_ >= static_cast<int>(all_specs_.size()))
    throw std::invalid_argument("ChimeraPeer rank out of range");
  if (peer_exchanges_.size() != all_specs_.size())
    throw std::invalid_argument(
        "peer_exchanges size must match all_specs size");
  for (std::size_t p = 0; p < all_specs_.size(); ++p) {
    if (all_specs_[p].substeps_per_window <= 0)
      throw std::invalid_argument("Substeps per window must be positive");
    if (static_cast<int>(p) != rank_ && peer_exchanges_[p] == nullptr)
      throw std::invalid_argument("Every peer rank requires a valid Exchange");
  }
  chimera_detail::validate_chimera_options(options_);
  sim_.transfer_mode = options_.transfer_mode;
  sim_.flip_ratio = options_.flip_ratio;
  build_static_overlap();
}

ChimeraPeer::ChimeraPeer(int rank, ChimeraDomainSpec local_spec,
                         ChimeraDomainSpec partner_spec,
                         sim::sync::Exchange &exchange, ChimeraOptions options)
    : ChimeraPeer(rank, make_two_rank_specs(rank, local_spec, partner_spec),
                  make_two_rank_exchanges(rank, exchange), options) {}

int ChimeraPeer::owner_of_world_point(std::array<float, 3> world_pos) const {
  for (std::size_t d = 0; d < all_specs_.size(); ++d) {
    if (chimera_detail::inside_box(
            all_specs_[d], all_specs_[d].transform.point_to_local(world_pos))) {
      return static_cast<int>(d);
    }
  }
  return -1;
}

void ChimeraPeer::build_static_overlap() {
  auto mine = chimera_detail::build_boundary_cache(all_specs_, rank_);
  my_fringes_ = std::move(mine.fringes);
  solid_wall_indices_ = std::move(mine.solid_wall_indices);

  links_.clear();
  for (int p = 0; p < static_cast<int>(all_specs_.size()); ++p) {
    if (p == rank_) continue;
    PeerLink link;
    link.peer_rank = p;
    link.exchange = peer_exchanges_[p];
    for (std::size_t f = 0; f < my_fringes_.size(); ++f) {
      if (my_fringes_[f].donor_domain == p)
        link.recv_fringe_indices.push_back(f);
    }
    const auto peer_cache = chimera_detail::build_boundary_cache(all_specs_, p);
    for (const auto &face : peer_cache.fringes) {
      if (face.donor_domain == rank_) link.send_fringes.push_back(face);
    }
    links_.push_back(std::move(link));
  }
}

bool ChimeraPeer::add_world_particle(std::array<float, 3> world_position,
                                     std::array<float, 3> world_velocity) {
  if (owner_of_world_point(world_position) != rank_) return false;
  const auto local_pos =
      all_specs_[rank_].transform.point_to_local(world_position);
  const auto local_vel =
      all_specs_[rank_].transform.vector_to_local(world_velocity);
  chimera_detail::append_particle(sim_.particles, local_pos, local_vel);
  return true;
}

void ChimeraPeer::seed_block_from_rank(int source_rank,
                                       std::array<float, 3> local_origin,
                                       std::array<float, 3> local_size,
                                       std::array<int, 3> samples,
                                       std::array<float, 3> world_velocity) {
  const auto &source_spec = all_specs_.at(source_rank);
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
  return {sim_.particles,     sim_.grid.velocity,        sim_.grid.previous,
          sim_.grid.pressure, sim_.grid.volume_fraction, sim_.grid.cell_types};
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
  sim_.grid.volume_fraction.values = snapshot.volume_fraction.values;
  sim_.grid.cell_types = snapshot.cell_types;
}

std::vector<float> ChimeraPeer::sample_send_velocities(
    const PeerLink &link) const {
  const auto &lat = all_specs_[rank_].lattice;
  const auto &peer_spec = all_specs_[link.peer_rank];
  std::vector<float> result(link.send_fringes.size(),
                            std::numeric_limits<float>::quiet_NaN());
  for (std::size_t f = 0; f < link.send_fringes.size(); ++f) {
    const auto &face = link.send_fringes[f];
    const int ci = std::clamp(
        static_cast<int>((face.partner_local_position[0] - lat.origin[0]) /
                         lat.spacing),
        0, lat.nx - 1);
    const int cj = std::clamp(
        static_cast<int>((face.partner_local_position[1] - lat.origin[1]) /
                         lat.spacing),
        0, lat.ny - 1);
    const int ck = std::clamp(
        static_cast<int>((face.partner_local_position[2] - lat.origin[2]) /
                         lat.spacing),
        0, lat.nz - 1);
    if (sim_.grid.cell_types[lat.index(ci, cj, ck)] != CellType::fluid)
      continue;
    const auto local_v = chimera_detail::sample_staggered_local(
        sim_.grid.velocity, face.partner_local_position);
    const auto world_v = all_specs_[rank_].transform.vector_to_world(local_v);
    const auto peer_v = peer_spec.transform.vector_to_local(world_v);
    result[f] = peer_v[face.axis];
  }
  return result;
}

std::vector<float> ChimeraPeer::sample_send_pressures(
    const PeerLink &link) const {
  std::vector<float> result(link.send_fringes.size(), 0.0f);
  std::span<const CellType> wet_cells;
  if (chimera_detail::has_plic_volume(sim_)) wet_cells = sim_.grid.cell_types;
  const auto gravity =
      all_specs_[rank_].transform.vector_to_local(options_.world_gravity);
  for (std::size_t f = 0; f < link.send_fringes.size(); ++f) {
    result[f] = chimera_detail::sample_fringe_pressure(
        sim_.grid.pressure, link.send_fringes[f].partner_local_position,
        wet_cells, gravity);
  }
  return result;
}

ChimeraPeerWindowStats ChimeraPeer::step_window(float window_dt) {
  if (!std::isfinite(window_dt) || window_dt <= 0.0f)
    throw std::invalid_argument("Window timestep must be positive");

  const Snapshot start = capture_snapshot();

  const auto exchange_fringes = [&](std::vector<float> &vel_out,
                                    std::vector<float> &pres_out) {
    vel_out.assign(my_fringes_.size(), std::numeric_limits<float>::quiet_NaN());
    pres_out.assign(my_fringes_.size(), 0.0f);
    for (const auto &link : links_) {
      if (link.recv_fringe_indices.empty() && link.send_fringes.empty())
        continue;
      const auto in_v = swap_floats(*link.exchange, sim::sync::Stage::velocity,
                                    sample_send_velocities(link),
                                    link.recv_fringe_indices.size());
      const auto in_p = swap_floats(*link.exchange, sim::sync::Stage::pressure,
                                    sample_send_pressures(link),
                                    link.recv_fringe_indices.size());
      for (std::size_t i = 0; i < link.recv_fringe_indices.size(); ++i) {
        vel_out[link.recv_fringe_indices[i]] = in_v[i];
        pres_out[link.recv_fringe_indices[i]] = in_p[i];
      }
    }
  };

  std::vector<float> fringe_start, pressure_start;
  exchange_fringes(fringe_start, pressure_start);
  auto fringe_end = fringe_start;
  auto pressure_end = pressure_start;

  ChimeraPeerWindowStats stats;
  Particles exited_to_partner;
  const int substeps = all_specs_[rank_].substeps_per_window;
  const float dt = window_dt / float(substeps);
  std::vector<float> substep_v(my_fringes_.size(), 0.0f);
  std::vector<float> substep_p(my_fringes_.size(), 0.0f);
  std::vector<BoundaryPressureBC> dirichlet_scratch;
  const chimera_detail::BoundaryCache boundary{my_fringes_,
                                               solid_wall_indices_};

  for (int iter = 0; iter < options_.max_iterations; ++iter) {
    restore_snapshot(start);
    exited_to_partner = Particles{};
    for (int s = 0; s < substeps; ++s) {
      const float alpha = float(s + 1) / float(substeps);
      for (std::size_t f = 0; f < my_fringes_.size(); ++f) {
        if (std::isfinite(fringe_start[f]) && std::isfinite(fringe_end[f])) {
          substep_v[f] =
              fringe_start[f] + alpha * (fringe_end[f] - fringe_start[f]);
        } else if (std::isfinite(fringe_end[f])) {
          substep_v[f] = fringe_end[f];
        } else {
          substep_v[f] = std::numeric_limits<float>::quiet_NaN();
        }
        substep_p[f] =
            options_.transfer_mode == TransferMode::apic &&
                    !std::isfinite(fringe_start[f])
                ? pressure_end[f]
                : std::lerp(pressure_start[f], pressure_end[f], alpha);
      }
      chimera_detail::run_chimera_substep(
          sim_, all_specs_, rank_, options_, boundary, dt, iter > 0 || s > 0,
          substep_v, substep_p, exited_to_partner, dirichlet_scratch);
    }

    std::vector<float> latest_v, latest_p;
    exchange_fringes(latest_v, latest_p);
    const float omega = (iter == 0) ? 1.0f : options_.relaxation;
    float local_du = 0.0f, local_dp = 0.0f;
    float local_wet_state_changed = 0.0f;
    for (std::size_t f = 0; f < my_fringes_.size(); ++f) {
      const bool latest_wet = std::isfinite(latest_v[f]);
      const bool prev_wet = std::isfinite(fringe_end[f]);
      if (latest_wet != prev_wet) local_wet_state_changed = 1.0f;
      if (latest_wet) {
        if (prev_wet) {
          local_du = std::max(local_du, std::abs(latest_v[f] - fringe_end[f]));
          fringe_end[f] += omega * (latest_v[f] - fringe_end[f]);
        } else {
          fringe_end[f] = latest_v[f];
        }
      } else {
        fringe_end[f] = std::numeric_limits<float>::quiet_NaN();
      }
      local_dp = std::max(local_dp, std::abs(latest_p[f] - pressure_end[f]));
      pressure_end[f] += omega * (latest_p[f] - pressure_end[f]);
    }

    // All-to-all convergence max across all peer links so every rank agrees.
    float global_du = local_du;
    float global_dp = local_dp;
    float global_wet_state_changed = local_wet_state_changed;
    for (const auto &link : links_) {
      const auto peer_metrics =
          swap_floats(*link.exchange, sim::sync::Stage::convergence,
                      {local_du, local_dp, local_wet_state_changed},
                      chimera_detail::convergence_metric_count);
      global_du = std::max(global_du, peer_metrics[0]);
      global_dp = std::max(global_dp, peer_metrics[1]);
      global_wet_state_changed =
          std::max(global_wet_state_changed, peer_metrics[2]);
    }
    stats.iterations = iter + 1;
    stats.max_fringe_velocity_change = global_du;
    stats.max_fringe_pressure_jump = global_dp;
    if (iter > 0 && global_wet_state_changed == 0.0f &&
        global_du <= options_.velocity_tolerance &&
        global_dp <= options_.pressure_tolerance) {
      stats.converged = true;
      break;
    }
  }

  // Partition outgoing markers by destination rank.
  std::vector<std::vector<float>> outgoing_by_rank(all_specs_.size());
  const auto pack_to =
      [&](int dst_rank, std::array<float, 3> world_pos,
          std::array<float, 3> world_vel,
          const std::array<std::array<float, 3>, 3> &world_affine,
          float donor_cell_fraction) {
        auto &buf = outgoing_by_rank[dst_rank];
        buf.insert(
            buf.end(),
            {world_pos[0], world_pos[1], world_pos[2], world_vel[0],
             world_vel[1], world_vel[2], world_affine[0][0], world_affine[0][1],
             world_affine[0][2], world_affine[1][0], world_affine[1][1],
             world_affine[1][2], world_affine[2][0], world_affine[2][1],
             world_affine[2][2], donor_cell_fraction});
      };

  const auto &lat = all_specs_[rank_].lattice;
  const float eps = chimera_detail::handoff_clamp_epsilon_cells * lat.spacing;
  const float donor_cell_fraction = chimera_detail::has_plic_volume(sim_)
                                        ? chimera_detail::fringe_marker_volume
                                        : 0.0f;
  for (std::size_t p = 0; p < exited_to_partner.size(); ++p) {
    std::array<float, 3> lp{exited_to_partner.x[p], exited_to_partner.y[p],
                            exited_to_partner.z[p]};
    const std::array<float, 3> lv{exited_to_partner.vx[p],
                                  exited_to_partner.vy[p],
                                  exited_to_partner.vz[p]};
    const auto la = chimera_detail::particle_affine(exited_to_partner, p);
    const auto wp = all_specs_[rank_].transform.point_to_world(lp);
    const auto wv = all_specs_[rank_].transform.vector_to_world(lv);
    const int dst = owner_of_world_point(wp);
    if (dst >= 0 && dst != rank_) {
      pack_to(dst, wp, wv, all_specs_[rank_].transform.tensor_to_world(la),
              donor_cell_fraction);
    } else {
      lp[0] = std::clamp(lp[0], lat.origin[0] + eps,
                         lat.origin[0] + lat.nx * lat.spacing - eps);
      lp[1] = std::clamp(lp[1], lat.origin[1] + eps,
                         lat.origin[1] + lat.ny * lat.spacing - eps);
      lp[2] = std::clamp(lp[2], lat.origin[2] + eps,
                         lat.origin[2] + lat.nz * lat.spacing - eps);
      chimera_detail::append_particle(sim_.particles, lp, lv, la);
    }
  }

  Particles kept;
  for (std::size_t p = 0; p < sim_.particles.size(); ++p) {
    const std::array<float, 3> lp{sim_.particles.x[p], sim_.particles.y[p],
                                  sim_.particles.z[p]};
    const std::array<float, 3> lv{sim_.particles.vx[p], sim_.particles.vy[p],
                                  sim_.particles.vz[p]};
    const auto la = chimera_detail::particle_affine(sim_.particles, p);
    const auto wp = all_specs_[rank_].transform.point_to_world(lp);
    const int dst = owner_of_world_point(wp);
    if (dst >= 0 && dst != rank_) {
      pack_to(dst, wp, all_specs_[rank_].transform.vector_to_world(lv),
              all_specs_[rank_].transform.tensor_to_world(la), 0.0f);
      continue;
    }
    chimera_detail::append_particle(kept, lp, lv, la);
  }
  sim_.particles = std::move(kept);

  const std::size_t marker_bytes =
      chimera_detail::marker_packet_floats * sizeof(float);

  for (const auto &link : links_) {
    const auto &out = outgoing_by_rank[link.peer_rank];
    stats.markers_sent += out.size() / chimera_detail::marker_packet_floats;
    std::vector<std::byte> raw_in;
    link.exchange->swap(sim::sync::Stage::migration,
                        std::as_bytes(std::span<const float>(out)), raw_in);
    if (raw_in.size() % marker_bytes != 0)
      throw std::runtime_error("Malformed Chimera marker migration payload");
    const std::size_t received = raw_in.size() / marker_bytes;
    stats.markers_received += received;
    std::vector<float> incoming_markers(received *
                                        chimera_detail::marker_packet_floats);
    if (!incoming_markers.empty())
      std::memcpy(incoming_markers.data(), raw_in.data(), raw_in.size());
    for (std::size_t m = 0; m < received; ++m) {
      const std::size_t base = m * chimera_detail::marker_packet_floats;
      const std::array<float, 3> wp{incoming_markers[base + 0],
                                    incoming_markers[base + 1],
                                    incoming_markers[base + 2]};
      const std::array<float, 3> wv{incoming_markers[base + 3],
                                    incoming_markers[base + 4],
                                    incoming_markers[base + 5]};
      const std::array<std::array<float, 3>, 3> wa{
          std::array<float, 3>{incoming_markers[base + 6],
                               incoming_markers[base + 7],
                               incoming_markers[base + 8]},
          std::array<float, 3>{incoming_markers[base + 9],
                               incoming_markers[base + 10],
                               incoming_markers[base + 11]},
          std::array<float, 3>{incoming_markers[base + 12],
                               incoming_markers[base + 13],
                               incoming_markers[base + 14]},
      };
      const float donor_cell_fraction = incoming_markers[base + 15];
      auto lp = all_specs_[rank_].transform.point_to_local(wp);
      if (!std::ranges::all_of(lp, [](float x) { return std::isfinite(x); }) ||
          !(donor_cell_fraction >= 0.0f &&
            donor_cell_fraction <= chimera_detail::fringe_marker_volume))
        throw std::runtime_error(
            "Invalid Chimera fringe marker volume or position");
      lp[0] = std::clamp(lp[0], lat.origin[0] + eps,
                         lat.origin[0] + lat.nx * lat.spacing - eps);
      lp[1] = std::clamp(lp[1], lat.origin[1] + eps,
                         lat.origin[1] + lat.ny * lat.spacing - eps);
      lp[2] = std::clamp(lp[2], lat.origin[2] + eps,
                         lat.origin[2] + lat.nz * lat.spacing - eps);
      const auto lv = all_specs_[rank_].transform.vector_to_local(wv);
      const auto la = all_specs_[rank_].transform.tensor_to_local(wa);
      chimera_detail::append_particle(sim_.particles, lp, lv, la);
      if (sim_.transfer_mode == TransferMode::apic)
        chimera_detail::deposit_fringe_volume(
            sim_.grid.volume_fraction, lp,
            all_specs_[link.peer_rank].lattice.spacing, donor_cell_fraction);
    }
  }

  stats.max_abs_divergence = sim_.diagnostics().max_abs_divergence;
  return stats;
}

}  // namespace flip
