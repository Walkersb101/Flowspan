#include "flip/chimera.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "chimera_internal.hpp"

namespace flip {

ChimeraSimulation::ChimeraSimulation(ChimeraDomainSpec primary,
                                     ChimeraDomainSpec secondary,
                                     ChimeraOptions options)
    : specs_{primary, secondary},
      options_(options),
      domains_{Simulation(primary.lattice), Simulation(secondary.lattice)} {
  for (int d = 0; d < 2; ++d) {
    if (specs_[d].substeps_per_window <= 0)
      throw std::invalid_argument("Substeps per window must be positive");
    domains_[d].flip_ratio = options_.flip_ratio;
  }
  if (options_.max_iterations <= 0)
    throw std::invalid_argument("Max iterations must be positive");
  if (!std::isfinite(options_.relaxation) || options_.relaxation <= 0.0f ||
      options_.relaxation > 1.0f)
    throw std::invalid_argument("Relaxation must be in (0, 1]");
  if (!std::isfinite(options_.velocity_tolerance) ||
      options_.velocity_tolerance < 0.0f)
    throw std::invalid_argument("Velocity tolerance must be non-negative");
  build_static_overlap();
}

void ChimeraSimulation::build_static_overlap() {
  for (int d = 0; d < 2; ++d) {
    auto cache = chimera_detail::build_boundary_cache(specs_[d], specs_[1 - d]);
    fringe_faces_[d] = std::move(cache.fringes);
    solid_wall_indices_[d] = std::move(cache.solid_wall_indices);
  }
}

int ChimeraSimulation::add_world_particle(std::array<float, 3> world_position,
                                          std::array<float, 3> world_velocity) {
  for (int d = 0; d < 2; ++d) {
    const auto local_pos = specs_[d].transform.point_to_local(world_position);
    if (chimera_detail::inside_box(specs_[d], local_pos)) {
      const auto local_vel =
          specs_[d].transform.vector_to_local(world_velocity);
      chimera_detail::append_particle(domains_[d].particles, local_pos,
                                      local_vel);
      return d;
    }
  }
  return -1;
}

void ChimeraSimulation::seed_local_block(int domain_index,
                                         std::array<float, 3> local_origin,
                                         std::array<float, 3> local_size,
                                         std::array<int, 3> samples,
                                         std::array<float, 3> world_velocity) {
  if (domain_index < 0 || domain_index > 1)
    throw std::out_of_range("Domain index must be 0 or 1");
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
        const auto world_pos =
            specs_[domain_index].transform.point_to_world(local_pos);
        add_world_particle(world_pos, world_velocity);
      }
    }
  }
}

std::array<float, 3> ChimeraSimulation::sample_world_velocity(
    int domain_index, std::array<float, 3> world_position) const {
  const auto local =
      specs_[domain_index].transform.point_to_local(world_position);
  const auto local_v = chimera_detail::sample_staggered_local(
      domains_[domain_index].grid.velocity, local);
  return specs_[domain_index].transform.vector_to_world(local_v);
}

float ChimeraSimulation::sample_world_pressure(
    int domain_index, std::array<float, 3> world_position) const {
  const auto local =
      specs_[domain_index].transform.point_to_local(world_position);
  return chimera_detail::sample_cell_centered_local(
      domains_[domain_index].grid.pressure, local);
}

ChimeraSimulation::DomainSnapshot ChimeraSimulation::capture_snapshot(
    int domain_index) const {
  const auto &sim = domains_[domain_index];
  return {sim.particles, sim.grid.velocity, sim.grid.previous,
          sim.grid.pressure, sim.grid.cell_types};
}

void ChimeraSimulation::restore_snapshot(int domain_index,
                                         const DomainSnapshot &snapshot) {
  auto &sim = domains_[domain_index];
  sim.particles = snapshot.particles;
  sim.grid.velocity.u.values = snapshot.velocity.u.values;
  sim.grid.velocity.v.values = snapshot.velocity.v.values;
  sim.grid.velocity.w.values = snapshot.velocity.w.values;
  sim.grid.previous.u.values = snapshot.previous.u.values;
  sim.grid.previous.v.values = snapshot.previous.v.values;
  sim.grid.previous.w.values = snapshot.previous.w.values;
  sim.grid.pressure.values = snapshot.pressure.values;
  sim.grid.cell_types = snapshot.cell_types;
}

std::array<std::size_t, 2> ChimeraSimulation::handoff_markers(
    const std::array<Particles, 2> &exited_to_partner) {
  std::array<std::size_t, 2> transferred{0, 0};
  std::array<Particles, 2> incoming;

  for (int d = 0; d < 2; ++d) {
    const int partner = 1 - d;
    const auto &exited = exited_to_partner[d];
    const auto &plat = specs_[partner].lattice;
    const float eps =
        chimera_detail::handoff_clamp_epsilon_cells * plat.spacing;
    for (std::size_t p = 0; p < exited.size(); ++p) {
      const std::array<float, 3> local_d{exited.x[p], exited.y[p], exited.z[p]};
      const std::array<float, 3> vel_d{exited.vx[p], exited.vy[p],
                                       exited.vz[p]};
      const auto world_pos = specs_[d].transform.point_to_world(local_d);
      const auto world_vel = specs_[d].transform.vector_to_world(vel_d);
      auto local_p = specs_[partner].transform.point_to_local(world_pos);
      const auto vel_p = specs_[partner].transform.vector_to_local(world_vel);
      local_p[0] = std::clamp(local_p[0], plat.origin[0] + eps,
                              plat.origin[0] + plat.nx * plat.spacing - eps);
      local_p[1] = std::clamp(local_p[1], plat.origin[1] + eps,
                              plat.origin[1] + plat.ny * plat.spacing - eps);
      local_p[2] = std::clamp(local_p[2], plat.origin[2] + eps,
                              plat.origin[2] + plat.nz * plat.spacing - eps);
      chimera_detail::append_particle(incoming[partner], local_p, vel_p);
      ++transferred[d];
    }
  }

  // Domain 0 -> Domain 1: markers that exited Domain 0's box into Domain 1.
  {
    auto &src = domains_[0].particles;
    Particles kept;
    for (std::size_t p = 0; p < src.size(); ++p) {
      const std::array<float, 3> local0{src.x[p], src.y[p], src.z[p]};
      const std::array<float, 3> vel0{src.vx[p], src.vy[p], src.vz[p]};
      if (!chimera_detail::inside_box(specs_[0], local0)) {
        const auto world_pos = specs_[0].transform.point_to_world(local0);
        const auto local1 = specs_[1].transform.point_to_local(world_pos);
        if (chimera_detail::inside_box(specs_[1], local1)) {
          const auto world_vel = specs_[0].transform.vector_to_world(vel0);
          const auto vel1 = specs_[1].transform.vector_to_local(world_vel);
          chimera_detail::append_particle(incoming[1], local1, vel1);
          ++transferred[0];
          continue;
        }
      }
      chimera_detail::append_particle(kept, local0, vel0);
    }
    src = std::move(kept);
  }

  // Domain 1 -> Domain 0: markers inside Domain 0's priority box.
  {
    auto &src = domains_[1].particles;
    Particles kept;
    for (std::size_t p = 0; p < src.size(); ++p) {
      const std::array<float, 3> local1{src.x[p], src.y[p], src.z[p]};
      const std::array<float, 3> vel1{src.vx[p], src.vy[p], src.vz[p]};
      const auto world_pos = specs_[1].transform.point_to_world(local1);
      const auto local0 = specs_[0].transform.point_to_local(world_pos);
      if (chimera_detail::inside_box(specs_[0], local0)) {
        const auto world_vel = specs_[1].transform.vector_to_world(vel1);
        const auto vel0 = specs_[0].transform.vector_to_local(world_vel);
        chimera_detail::append_particle(incoming[0], local0, vel0);
        ++transferred[1];
        continue;
      }
      chimera_detail::append_particle(kept, local1, vel1);
    }
    src = std::move(kept);
  }

  for (int d = 0; d < 2; ++d) {
    auto &dst = domains_[d].particles;
    const auto &add = incoming[d];
    for (std::size_t p = 0; p < add.size(); ++p)
      chimera_detail::append_particle(dst, {add.x[p], add.y[p], add.z[p]},
                                      {add.vx[p], add.vy[p], add.vz[p]});
  }
  return transferred;
}

ChimeraWindowStats ChimeraSimulation::step_window(float window_dt) {
  if (!std::isfinite(window_dt) || window_dt <= 0.0f)
    throw std::invalid_argument("Window timestep must be positive");

  const std::array<DomainSnapshot, 2> start{capture_snapshot(0),
                                            capture_snapshot(1)};

  const auto sample_fringe_v = [&](int receiver,
                                   const sim::StaggeredFaces &partner_vel) {
    const int partner = 1 - receiver;
    const auto &fringes = fringe_faces_[receiver];
    std::vector<float> result(fringes.size(), 0.0f);
    for (std::size_t f = 0; f < fringes.size(); ++f) {
      const auto &face = fringes[f];
      const auto partner_local_v = chimera_detail::sample_staggered_local(
          partner_vel, face.partner_local_position);
      const auto world_v =
          specs_[partner].transform.vector_to_world(partner_local_v);
      const auto receiver_local_v =
          specs_[receiver].transform.vector_to_local(world_v);
      result[f] = receiver_local_v[face.axis];
    }
    return result;
  };

  const auto sample_fringe_p = [&](int receiver,
                                   const Field3D &partner_pressure) {
    const auto &fringes = fringe_faces_[receiver];
    std::vector<float> result(fringes.size(), 0.0f);
    for (std::size_t f = 0; f < fringes.size(); ++f) {
      result[f] = chimera_detail::sample_cell_centered_local(
          partner_pressure, fringes[f].partner_local_position);
    }
    return result;
  };

  std::array<std::vector<float>, 2> fringe_start{
      sample_fringe_v(0, start[1].velocity),
      sample_fringe_v(1, start[0].velocity),
  };
  std::array<std::vector<float>, 2> fringe_end = fringe_start;

  std::array<std::vector<float>, 2> pressure_start{
      sample_fringe_p(0, start[1].pressure),
      sample_fringe_p(1, start[0].pressure),
  };
  std::array<std::vector<float>, 2> pressure_end = pressure_start;

  ChimeraWindowStats stats;
  std::array<Particles, 2> exited_to_partner;
  std::vector<BoundaryPressureBC> dirichlet_scratch;
  for (int iter = 0; iter < options_.max_iterations; ++iter) {
    float max_change = 0.0f;
    stats.max_fringe_pressure_jump = 0.0f;
    for (int d = 0; d < 2; ++d) {
      restore_snapshot(d, start[d]);
      exited_to_partner[d] = Particles{};
      const int substeps = specs_[d].substeps_per_window;
      const float dt = window_dt / float(substeps);
      std::vector<float> substep_v(fringe_faces_[d].size(), 0.0f);
      std::vector<float> substep_p(fringe_faces_[d].size(), 0.0f);
      const chimera_detail::BoundaryCache boundary{fringe_faces_[d],
                                                   solid_wall_indices_[d]};
      for (int s = 0; s < substeps; ++s) {
        const float alpha = float(s + 1) / float(substeps);
        for (std::size_t f = 0; f < substep_v.size(); ++f) {
          substep_v[f] = fringe_start[d][f] +
                         alpha * (fringe_end[d][f] - fringe_start[d][f]);
          substep_p[f] = pressure_start[d][f] +
                         alpha * (pressure_end[d][f] - pressure_start[d][f]);
        }
        chimera_detail::run_chimera_substep(
            domains_[d], specs_[d], specs_[1 - d], options_, boundary, dt,
            iter > 0 || s > 0, substep_v, substep_p, exited_to_partner[d],
            dirichlet_scratch);
      }

      const int partner = 1 - d;
      const auto latest_v = sample_fringe_v(partner, domains_[d].grid.velocity);
      const auto latest_p = sample_fringe_p(partner, domains_[d].grid.pressure);
      const float omega = (iter == 0) ? 1.0f : options_.relaxation;
      for (std::size_t f = 0; f < latest_v.size(); ++f) {
        max_change = std::max(max_change,
                              std::abs(latest_v[f] - fringe_end[partner][f]));
        fringe_end[partner][f] +=
            omega * (latest_v[f] - fringe_end[partner][f]);
        stats.max_fringe_pressure_jump =
            std::max(stats.max_fringe_pressure_jump,
                     std::abs(latest_p[f] - pressure_end[partner][f]));
        pressure_end[partner][f] +=
            omega * (latest_p[f] - pressure_end[partner][f]);
      }
    }

    stats.iterations = iter + 1;
    stats.max_fringe_velocity_change = max_change;
    if (iter > 0 && max_change <= options_.velocity_tolerance &&
        stats.max_fringe_pressure_jump <= options_.pressure_tolerance) {
      stats.converged = true;
      break;
    }
  }

  stats.markers_transferred = handoff_markers(exited_to_partner);
  for (int d = 0; d < 2; ++d)
    stats.max_abs_divergence[d] = domains_[d].diagnostics().max_abs_divergence;
  return stats;
}

}  // namespace flip
