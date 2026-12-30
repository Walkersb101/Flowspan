#include "flip/chimera.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "chimera_internal.hpp"

namespace flip {

ChimeraSimulation::ChimeraSimulation(std::vector<ChimeraDomainSpec> specs,
                                     ChimeraOptions options)
    : specs_(std::move(specs)), options_(options) {
  if (specs_.empty())
    throw std::invalid_argument("ChimeraSimulation requires at least 1 domain");
  domains_.reserve(specs_.size());
  for (const auto &spec : specs_) {
    if (spec.substeps_per_window <= 0)
      throw std::invalid_argument("Substeps per window must be positive");
    domains_.push_back(
        std::unique_ptr<Simulation>(new Simulation(spec.lattice)));
    domains_.back()->transfer_mode = options_.transfer_mode;
    domains_.back()->flip_ratio = options_.flip_ratio;
  }
  chimera_detail::validate_chimera_options(options_);
  build_static_overlap();
}

ChimeraSimulation::ChimeraSimulation(ChimeraDomainSpec primary,
                                     ChimeraDomainSpec secondary,
                                     ChimeraOptions options)
    : ChimeraSimulation(std::vector<ChimeraDomainSpec>{primary, secondary},
                        options) {}

void ChimeraSimulation::build_static_overlap() {
  const std::size_t count = specs_.size();
  fringe_faces_.resize(count);
  solid_wall_indices_.resize(count);
  for (std::size_t d = 0; d < count; ++d) {
    auto cache =
        chimera_detail::build_boundary_cache(specs_, static_cast<int>(d));
    fringe_faces_[d] = std::move(cache.fringes);
    solid_wall_indices_[d] = std::move(cache.solid_wall_indices);
  }
}

int ChimeraSimulation::add_world_particle(std::array<float, 3> world_position,
                                          std::array<float, 3> world_velocity) {
  // Prefer the finest containing domain (smallest spacing, ties broken by
  // lowest index) so interior nested refinement patches receive particles
  // while equal-resolution Chimera overlaps keep lowest-index priority.
  int best = -1;
  float best_spacing = std::numeric_limits<float>::infinity();
  for (std::size_t d = 0; d < specs_.size(); ++d) {
    const auto local_pos = specs_[d].transform.point_to_local(world_position);
    if (chimera_detail::inside_box(specs_[d], local_pos) &&
        specs_[d].lattice.spacing < best_spacing) {
      best = static_cast<int>(d);
      best_spacing = specs_[d].lattice.spacing;
    }
  }
  if (best < 0) return -1;
  const auto local_pos = specs_[best].transform.point_to_local(world_position);
  const auto local_vel = specs_[best].transform.vector_to_local(world_velocity);
  chimera_detail::append_particle(domains_[best]->particles, local_pos,
                                  local_vel);
  return best;
}

void ChimeraSimulation::seed_local_block(int domain_index,
                                         std::array<float, 3> local_origin,
                                         std::array<float, 3> local_size,
                                         std::array<int, 3> samples,
                                         std::array<float, 3> world_velocity) {
  if (domain_index < 0 || domain_index >= static_cast<int>(specs_.size()))
    throw std::out_of_range("Domain index out of range");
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

namespace {

template <class Predicate>
double subcell_fraction(const ChimeraDomainSpec &spec, int i, int j, int k,
                        const Predicate &include) {
  constexpr int samples_per_axis = 2;
  int count = 0;
  for (int sk = 0; sk < samples_per_axis; ++sk) {
    for (int sj = 0; sj < samples_per_axis; ++sj) {
      for (int si = 0; si < samples_per_axis; ++si) {
        const auto local_pos = spec.lattice.position(
            i, j, k,
            {(si + 0.5f) / samples_per_axis, (sj + 0.5f) / samples_per_axis,
             (sk + 0.5f) / samples_per_axis});
        count += include(spec.transform.point_to_world(local_pos));
      }
    }
  }
  return double(count) /
         (samples_per_axis * samples_per_axis * samples_per_axis);
}

}  // namespace

void ChimeraSimulation::initialize_volume_fraction(
    const std::function<bool(std::array<float, 3>)> &inside_world) {
  // Every solver needs the full liquid geometry for its pressure solve.
  // Apply overlap ownership only when measuring the combined volume.
  for (std::size_t d = 0; d < domains_.size(); ++d) {
    auto &f = domains_[d]->grid.volume_fraction;
    for (const auto [i, j, k] : f.cells())
      f(i, j, k) = static_cast<float>(
          subcell_fraction(specs_[d], i, j, k, inside_world));
  }
}

double ChimeraSimulation::total_volume_m3() const {
  double total = 0.0;
  for (std::size_t d = 0; d < domains_.size(); ++d) {
    const auto &f = domains_[d]->grid.volume_fraction;
    const double h = f.lattice.spacing;
    const double cell_vol = h * h * h;
    std::vector<const ChimeraDomainSpec *> higher_priority;
    for (std::size_t other = 0; other < specs_.size(); ++other) {
      const auto &spec = specs_[other];
      if (spec.lattice.spacing < h || (spec.lattice.spacing == h && other < d))
        higher_priority.push_back(&spec);
    }
    const auto owned = [&](std::array<float, 3> world_pos) {
      return std::ranges::none_of(higher_priority, [&](const auto *other) {
        return chimera_detail::inside_box(
            *other, other->transform.point_to_local(world_pos));
      });
    };
    for (const auto [i, j, k] : f.cells()) {
      const double frac = f(i, j, k);
      if (frac <= 0.0) continue;
      const double ownership =
          higher_priority.empty() ? 1.0
                                  : subcell_fraction(specs_[d], i, j, k, owned);
      total += frac * ownership * cell_vol;
    }
  }
  return total;
}

std::array<float, 3> ChimeraSimulation::sample_world_velocity(
    int domain_index, std::array<float, 3> world_position) const {
  const auto local =
      specs_[domain_index].transform.point_to_local(world_position);
  const auto local_v = chimera_detail::sample_staggered_local(
      domains_[domain_index]->grid.velocity, local);
  return specs_[domain_index].transform.vector_to_world(local_v);
}

float ChimeraSimulation::sample_world_pressure(
    int domain_index, std::array<float, 3> world_position) const {
  const auto local =
      specs_[domain_index].transform.point_to_local(world_position);
  return chimera_detail::sample_cell_centered_local(
      domains_[domain_index]->grid.pressure, local);
}

ChimeraSimulation::DomainSnapshot ChimeraSimulation::capture_snapshot(
    int domain_index) const {
  const auto &sim = *domains_[domain_index];
  return {sim.particles,     sim.grid.velocity,        sim.grid.previous,
          sim.grid.pressure, sim.grid.volume_fraction, sim.grid.cell_types};
}

void ChimeraSimulation::restore_snapshot(int domain_index,
                                         const DomainSnapshot &snapshot) {
  auto &sim = *domains_[domain_index];
  sim.particles = snapshot.particles;
  sim.grid.velocity.u.values = snapshot.velocity.u.values;
  sim.grid.velocity.v.values = snapshot.velocity.v.values;
  sim.grid.velocity.w.values = snapshot.velocity.w.values;
  sim.grid.previous.u.values = snapshot.previous.u.values;
  sim.grid.previous.v.values = snapshot.previous.v.values;
  sim.grid.previous.w.values = snapshot.previous.w.values;
  sim.grid.pressure.values = snapshot.pressure.values;
  sim.grid.volume_fraction.values = snapshot.volume_fraction.values;
  sim.grid.cell_types = snapshot.cell_types;
}

std::vector<std::size_t> ChimeraSimulation::handoff_markers(
    const std::vector<Particles> &exited_to_partner) {
  const std::size_t count = specs_.size();
  std::vector<std::size_t> received(count, 0);
  std::vector<Particles> incoming(count);

  const auto find_owner = [&](std::array<float, 3> world_pos,
                              int fallback_domain) -> int {
    int best = -1;
    float best_spacing = std::numeric_limits<float>::infinity();
    for (std::size_t d = 0; d < count; ++d) {
      if (chimera_detail::inside_box(
              specs_[d], specs_[d].transform.point_to_local(world_pos)) &&
          specs_[d].lattice.spacing < best_spacing) {
        best = static_cast<int>(d);
        best_spacing = specs_[d].lattice.spacing;
      }
    }
    return best >= 0 ? best : fallback_domain;
  };

  const auto route_marker =
      [&](int dst_domain, std::array<float, 3> world_pos,
          std::array<float, 3> world_vel,
          const std::array<std::array<float, 3>, 3> &world_affine,
          float donor_spacing, float donor_cell_fraction) {
        const auto &lat = specs_[dst_domain].lattice;
        const float eps =
            chimera_detail::handoff_clamp_epsilon_cells * lat.spacing;
        auto local_p = specs_[dst_domain].transform.point_to_local(world_pos);
        local_p[0] = std::clamp(local_p[0], lat.origin[0] + eps,
                                lat.origin[0] + lat.nx * lat.spacing - eps);
        local_p[1] = std::clamp(local_p[1], lat.origin[1] + eps,
                                lat.origin[1] + lat.ny * lat.spacing - eps);
        local_p[2] = std::clamp(local_p[2], lat.origin[2] + eps,
                                lat.origin[2] + lat.nz * lat.spacing - eps);
        const auto vel_p =
            specs_[dst_domain].transform.vector_to_local(world_vel);
        // Rotate affine velocity-gradient tensor into destination local frame:
        // C_dst = R_dst^T * C_world * R_dst.
        const auto affine_p =
            specs_[dst_domain].transform.tensor_to_local(world_affine);
        chimera_detail::append_particle(incoming[dst_domain], local_p, vel_p,
                                        affine_p);
        chimera_detail::deposit_fringe_volume(
            domains_[dst_domain]->grid.volume_fraction, local_p, donor_spacing,
            donor_cell_fraction);
        ++received[dst_domain];
      };

  // Use the accepted donor state before depositing any incoming volume.
  std::vector<bool> plic_donors;
  plic_donors.reserve(count);
  for (const auto &domain : domains_)
    plic_donors.push_back(chimera_detail::has_plic_volume(*domain));

  // Route particles that exited each domain during its substeps.
  for (std::size_t d = 0; d < count; ++d) {
    const auto &exited = exited_to_partner[d];
    for (std::size_t p = 0; p < exited.size(); ++p) {
      const std::array<float, 3> local_d{exited.x[p], exited.y[p], exited.z[p]};
      const std::array<float, 3> vel_d{exited.vx[p], exited.vy[p],
                                       exited.vz[p]};
      const auto affine_d = chimera_detail::particle_affine(exited, p);
      const auto world_pos = specs_[d].transform.point_to_world(local_d);
      const auto world_vel = specs_[d].transform.vector_to_world(vel_d);
      const auto world_affine = specs_[d].transform.tensor_to_world(affine_d);
      const int owner = find_owner(world_pos, static_cast<int>(d));
      const float donor_cell_fraction =
          owner != static_cast<int>(d) && plic_donors[d]
              ? chimera_detail::fringe_marker_volume
              : 0.0f;
      route_marker(owner, world_pos, world_vel, world_affine,
                   specs_[d].lattice.spacing, donor_cell_fraction);
    }
  }

  // Enforce overlap ownership (finest spacing, then lowest index). Both
  // grids already represent the overlap, so rerouting within it carries no F.
  for (std::size_t d = 0; d < count; ++d) {
    auto &src = domains_[d]->particles;
    Particles kept;
    for (std::size_t p = 0; p < src.size(); ++p) {
      const std::array<float, 3> lp{src.x[p], src.y[p], src.z[p]};
      const std::array<float, 3> lv{src.vx[p], src.vy[p], src.vz[p]};
      const auto la = chimera_detail::particle_affine(src, p);
      const auto wp = specs_[d].transform.point_to_world(lp);
      const int owner = find_owner(wp, static_cast<int>(d));
      if (owner != static_cast<int>(d)) {
        route_marker(owner, wp, specs_[d].transform.vector_to_world(lv),
                     specs_[d].transform.tensor_to_world(la),
                     specs_[d].lattice.spacing, 0.0f);
        continue;
      }
      chimera_detail::append_particle(kept, lp, lv, la);
    }
    src = std::move(kept);
  }

  for (std::size_t d = 0; d < count; ++d) {
    auto &dst = domains_[d]->particles;
    const auto &add = incoming[d];
    for (std::size_t p = 0; p < add.size(); ++p)
      chimera_detail::append_particle(dst, {add.x[p], add.y[p], add.z[p]},
                                      {add.vx[p], add.vy[p], add.vz[p]},
                                      chimera_detail::particle_affine(add, p));
  }
  return received;
}

ChimeraWindowStats ChimeraSimulation::step_window(float window_dt) {
  if (!std::isfinite(window_dt) || window_dt <= 0.0f)
    throw std::invalid_argument("Window timestep must be positive");

  const std::size_t count = specs_.size();
  std::vector<DomainSnapshot> start;
  start.reserve(count);
  for (std::size_t d = 0; d < count; ++d)
    start.push_back(capture_snapshot(static_cast<int>(d)));

  const auto donor_is_wet = [&](int donor, std::array<float, 3> local_pos,
                                bool from_start) {
    const auto &lat = specs_[donor].lattice;
    const int i = std::clamp(
        static_cast<int>((local_pos[0] - lat.origin[0]) / lat.spacing), 0,
        lat.nx - 1);
    const int j = std::clamp(
        static_cast<int>((local_pos[1] - lat.origin[1]) / lat.spacing), 0,
        lat.ny - 1);
    const int k = std::clamp(
        static_cast<int>((local_pos[2] - lat.origin[2]) / lat.spacing), 0,
        lat.nz - 1);
    const auto &types =
        from_start ? start[donor].cell_types : domains_[donor]->grid.cell_types;
    return types[lat.index(i, j, k)] == CellType::fluid;
  };

  const auto sample_fringe_v = [&](int receiver, bool from_start) {
    const auto &fringes = fringe_faces_[receiver];
    std::vector<float> result(fringes.size(),
                              std::numeric_limits<float>::quiet_NaN());
    for (std::size_t f = 0; f < fringes.size(); ++f) {
      const auto &face = fringes[f];
      const int donor = face.donor_domain;
      if (!donor_is_wet(donor, face.partner_local_position, from_start))
        continue;
      const auto &donor_vel =
          from_start ? start[donor].velocity : domains_[donor]->grid.velocity;
      const auto donor_local_v = chimera_detail::sample_staggered_local(
          donor_vel, face.partner_local_position);
      const auto world_v =
          specs_[donor].transform.vector_to_world(donor_local_v);
      const auto receiver_local_v =
          specs_[receiver].transform.vector_to_local(world_v);
      result[f] = receiver_local_v[face.axis];
    }
    return result;
  };

  std::vector<bool> plic_donors;
  plic_donors.reserve(count);
  for (const auto &domain : domains_)
    plic_donors.push_back(chimera_detail::has_plic_volume(*domain));

  const auto sample_fringe_p = [&](int receiver, bool from_start) {
    const auto &fringes = fringe_faces_[receiver];
    std::vector<float> result(fringes.size(), 0.0f);
    for (std::size_t f = 0; f < fringes.size(); ++f) {
      const auto &face = fringes[f];
      const int donor = face.donor_domain;
      const auto &donor_p =
          from_start ? start[donor].pressure : domains_[donor]->grid.pressure;
      const auto &donor_sim = *domains_[donor];
      std::span<const CellType> wet_cells;
      if (donor_sim.transfer_mode == TransferMode::apic && plic_donors[donor]) {
        wet_cells =
            from_start ? start[donor].cell_types : donor_sim.grid.cell_types;
      }
      result[f] = chimera_detail::sample_fringe_pressure(
          donor_p, face.partner_local_position, wet_cells,
          specs_[donor].transform.vector_to_local(options_.world_gravity));
    }
    return result;
  };

  std::vector<std::vector<float>> fringe_start(count), fringe_end(count);
  std::vector<std::vector<float>> pressure_start(count), pressure_end(count);
  for (std::size_t d = 0; d < count; ++d) {
    fringe_start[d] = sample_fringe_v(static_cast<int>(d), true);
    fringe_end[d] = fringe_start[d];
    pressure_start[d] = sample_fringe_p(static_cast<int>(d), true);
    pressure_end[d] = pressure_start[d];
  }

  ChimeraWindowStats stats;
  std::vector<Particles> exited_to_partner(count);
  std::vector<BoundaryPressureBC> dirichlet_scratch;
  for (int iter = 0; iter < options_.max_iterations; ++iter) {
    float max_change = 0.0f;
    bool wet_state_changed = false;
    stats.max_fringe_pressure_jump = 0.0f;
    for (std::size_t d = 0; d < count; ++d) {
      restore_snapshot(static_cast<int>(d), start[d]);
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
          if (std::isfinite(fringe_start[d][f]) &&
              std::isfinite(fringe_end[d][f])) {
            substep_v[f] = fringe_start[d][f] +
                           alpha * (fringe_end[d][f] - fringe_start[d][f]);
          } else if (std::isfinite(fringe_end[d][f])) {
            substep_v[f] = fringe_end[d][f];
          } else {
            substep_v[f] = std::numeric_limits<float>::quiet_NaN();
          }
          substep_p[f] =
              options_.transfer_mode == TransferMode::apic &&
                      !std::isfinite(fringe_start[d][f])
                  ? pressure_end[d][f]
                  : std::lerp(pressure_start[d][f], pressure_end[d][f], alpha);
        }
        chimera_detail::run_chimera_substep(
            *domains_[d], specs_, static_cast<int>(d), options_, boundary, dt,
            iter > 0 || s > 0, substep_v, substep_p, exited_to_partner[d],
            dirichlet_scratch);
      }
    }

    // Refresh all domains' end-of-window fringe velocity & pressure targets.
    const float omega = (iter == 0) ? 1.0f : options_.relaxation;
    for (std::size_t d = 0; d < count; ++d) {
      const auto latest_v = sample_fringe_v(static_cast<int>(d), false);
      const auto latest_p = sample_fringe_p(static_cast<int>(d), false);
      for (std::size_t f = 0; f < latest_v.size(); ++f) {
        const bool latest_wet = std::isfinite(latest_v[f]);
        const bool prev_wet = std::isfinite(fringe_end[d][f]);
        if (latest_wet != prev_wet) wet_state_changed = true;
        if (latest_wet) {
          if (prev_wet) {
            max_change =
                std::max(max_change, std::abs(latest_v[f] - fringe_end[d][f]));
            fringe_end[d][f] += omega * (latest_v[f] - fringe_end[d][f]);
          } else {
            fringe_end[d][f] = latest_v[f];
          }
        } else {
          fringe_end[d][f] = std::numeric_limits<float>::quiet_NaN();
        }
        stats.max_fringe_pressure_jump =
            std::max(stats.max_fringe_pressure_jump,
                     std::abs(latest_p[f] - pressure_end[d][f]));
        pressure_end[d][f] += omega * (latest_p[f] - pressure_end[d][f]);
      }
    }

    stats.iterations = iter + 1;
    stats.max_fringe_velocity_change = max_change;
    if (iter > 0 && !wet_state_changed &&
        max_change <= options_.velocity_tolerance &&
        stats.max_fringe_pressure_jump <= options_.pressure_tolerance) {
      stats.converged = true;
      break;
    }
  }

  stats.markers_received = handoff_markers(exited_to_partner);
  stats.max_abs_divergence.resize(count);
  for (std::size_t d = 0; d < count; ++d)
    stats.max_abs_divergence[d] = domains_[d]->diagnostics().max_abs_divergence;
  return stats;
}

std::vector<ChimeraDomainSpec> make_nested_chimera_specs(
    sim::Lattice3D base_lattice, std::array<float, 3> world_min,
    std::array<float, 3> world_max, int refinement_factor, int buffer_cells) {
  if (refinement_factor < chimera_detail::refinement_step_ratio ||
      (refinement_factor & (refinement_factor - 1)) != 0)
    throw std::invalid_argument(
        "Refinement factor must be a power of two >= 2");
  if (buffer_cells < 0)
    throw std::invalid_argument("Buffer cells must be non-negative");

  const std::array<int, 3> base_dims{base_lattice.nx, base_lattice.ny,
                                     base_lattice.nz};
  const double base_h = double(base_lattice.spacing);
  std::array<double, 3> clamped_min{};
  std::array<double, 3> clamped_max{};
  for (int axis = 0; axis < 3; ++axis) {
    if (!std::isfinite(world_min[axis]) || !std::isfinite(world_max[axis]) ||
        !(world_min[axis] < world_max[axis]))
      throw std::invalid_argument(
          "Nested refinement bounds must be finite with world_min < world_max");
    const double base_min = double(base_lattice.origin[axis]);
    const double base_max = base_min + double(base_dims[axis]) * base_h;
    clamped_min[axis] = std::max(double(world_min[axis]), base_min);
    clamped_max[axis] = std::min(double(world_max[axis]), base_max);
    if (!(clamped_min[axis] < clamped_max[axis]))
      throw std::invalid_argument(
          "Nested refinement region must overlap base_lattice");
  }

  int num_levels = 0;
  for (int f = refinement_factor; f > 1; f >>= 1) ++num_levels;

  // Build refined levels from finest (num_levels) down to 1 so each
  // intermediate level encloses its child plus `buffer_cells` parent cells,
  // snapped to its parent's cell boundaries.
  std::vector<ChimeraDomainSpec> fine_levels_desc;
  fine_levels_desc.reserve(static_cast<std::size_t>(num_levels));

  std::array<double, 3> child_min = clamped_min;
  std::array<double, 3> child_max = clamped_max;
  for (int level = num_levels; level >= 1; --level) {
    const int parent_scale = 1 << (level - 1);
    const int level_scale = 1 << level;
    const double parent_h = base_h / double(parent_scale);
    const double level_h = base_h / double(level_scale);
    const int pad = (level < num_levels) ? buffer_cells : 0;

    std::array<int, 3> level_dims{};
    std::array<float, 3> level_origin{};
    std::array<double, 3> level_min{};
    std::array<double, 3> level_max{};
    for (int axis = 0; axis < 3; ++axis) {
      const int parent_cells = base_dims[axis] * parent_scale;
      const double base_origin = double(base_lattice.origin[axis]);
      const double rel_min = (child_min[axis] - base_origin) / parent_h;
      const double rel_max = (child_max[axis] - base_origin) / parent_h;
      int p_min = static_cast<int>(std::floor(
                      rel_min + chimera_detail::boundary_snap_epsilon)) -
                  pad;
      int p_max = static_cast<int>(std::ceil(
                      rel_max - chimera_detail::boundary_snap_epsilon)) +
                  pad;
      p_min = std::clamp(p_min, 0, parent_cells - 1);
      p_max = std::clamp(p_max, p_min + 1, parent_cells);

      level_min[axis] = base_origin + double(p_min) * parent_h;
      level_max[axis] = base_origin + double(p_max) * parent_h;
      level_origin[axis] = static_cast<float>(level_min[axis]);
      level_dims[axis] =
          chimera_detail::refinement_step_ratio * (p_max - p_min);
    }

    fine_levels_desc.push_back(ChimeraDomainSpec{
        sim::Lattice3D(level_dims[0], level_dims[1], level_dims[2],
                       static_cast<float>(level_h), level_origin),
        sim::RigidTransform3D::identity(),
        level_scale,
    });
    child_min = level_min;
    child_max = level_max;
  }

  std::vector<ChimeraDomainSpec> specs;
  specs.reserve(static_cast<std::size_t>(num_levels + 1));
  specs.push_back(
      ChimeraDomainSpec{base_lattice, sim::RigidTransform3D::identity(), 1});
  for (auto it = fine_levels_desc.rbegin(); it != fine_levels_desc.rend(); ++it)
    specs.push_back(*it);
  return specs;
}

}  // namespace flip
