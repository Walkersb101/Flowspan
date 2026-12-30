#include "flip/multirate.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <utility>

#include "../deposited_mass_projection.hpp"
#include "../plic_advection.hpp"
#include "../step_stages.hpp"
#include "flip/plic.hpp"
#include "flip/timestep_blend.hpp"
#include "geometry.hpp"
#include "halo.hpp"
#include "markers.hpp"
#include "seam_projection.hpp"
#include "sync/window_schedule.hpp"
#include "timed_markers.hpp"

namespace flip {
using namespace split_detail;
using sim::sync::WindowSchedule;

namespace {
using FaceValues = std::vector<float>;
struct Interval {
  double dt;
  std::array<std::size_t, 2> step;
};

// Common advection boundaries permit handoff without synchronizing the
// participants' pressure steps.
std::vector<Interval> interface_intervals(
    const std::array<WindowSchedule, 2> &schedules) {
  std::vector<Interval> result;
  std::array<std::size_t, 2> index{};
  while (index[0] < schedules[0].size() && index[1] < schedules[1].size()) {
    const auto a = schedules[0][index[0]];
    const auto b = schedules[1][index[1]];
    if (const auto overlap = intersect(a, b))
      result.push_back({overlap->end_seconds - overlap->start_seconds, index});
    index[0] += a.end_seconds <= b.end_seconds;
    index[1] += b.end_seconds <= a.end_seconds;
  }
  return result;
}

// The receiver's deposition provides the start-time velocity. Apply the
// latest donor projection increment in the overlap, with a hold between
// donor updates. Own the seam normal velocity separately.
void apply_donor_increment(MacGrid &grid, const MacGrid &donor, bool left,
                           float timestep_ratio) {
  const int half = grid.cells.ny / 2;
  auto copy = [&](Field3D &field, const Field3D &previous, const Field3D &peer,
                  const Field3D &peer_previous, bool normal) {
    const int destination = left ? half + normal : 0;
    const int source = left ? halo + normal : half - halo;
    visit_columns(destination, halo, field.lattice, [&](int i, int j, int k) {
      const int peer_i = source + i - destination;
      field(i, j, k) =
          previous(i, j, k) +
          timestep_ratio * (peer(peer_i, j, k) - peer_previous(peer_i, j, k));
    });
  };
  copy(grid.velocity.u, grid.previous.u, donor.velocity.u, donor.previous.u,
       true);
  copy(grid.velocity.v, grid.previous.v, donor.velocity.v, donor.previous.v,
       false);
  copy(grid.velocity.w, grid.previous.w, donor.velocity.w, donor.previous.w,
       false);
}

// A sealed subdomain requires zero net normal flux through the seam. Project
// onto the zero-sum subspace and absorb single-precision rounding residual so
// the double-precision flux sum matches the sealed compatibility check.
void enforce_zero_sum(FaceValues &velocity) {
  const double mean =
      std::accumulate(velocity.begin(), velocity.end(), 0.0) / velocity.size();
  for (float &u : velocity) u = static_cast<float>(double(u) - mean);
  for (int pass = 0; pass < 4; ++pass) {
    const double sum = std::accumulate(velocity.begin(), velocity.end(), 0.0);
    if (sum == 0.0) break;
    auto best = std::ranges::min_element(
        velocity, [](float a, float b) { return std::abs(a) < std::abs(b); });
    *best = static_cast<float>(double(*best) - sum);
  }
}

double mean_pressure_jump(const SeamProjectionResult &left,
                          const SeamProjectionResult &right) {
  double sum = 0;
  for (std::size_t f = 0; f < left.specific_pressure.size(); ++f)
    sum += double(left.specific_pressure[f]) - right.specific_pressure[f];
  return sum / left.specific_pressure.size();
}

void shift_owned_pressure(MacGrid &grid, bool left, double offset) {
  if (offset == 0) return;
  const int half = grid.cells.ny / 2;
  const int begin = left ? 0 : halo;
  visit_columns(begin, half, grid.cells, [&](int i, int j, int k) {
    if (grid.cell_types[grid.cells.index(i, j, k)] == CellType::fluid)
      grid.pressure(i, j, k) =
          static_cast<float>(double(grid.pressure(i, j, k)) + offset);
  });
}

// Copy the mutable fields needed to restart a multirate iteration from a
// prepared window start without reallocating grid or particle storage.
void copy_prepared_grid(MacGrid &dst, const MacGrid &src) {
  dst.velocity.u.values = src.velocity.u.values;
  dst.velocity.v.values = src.velocity.v.values;
  dst.velocity.w.values = src.velocity.w.values;
  dst.previous.u.values = src.previous.u.values;
  dst.previous.v.values = src.previous.v.values;
  dst.previous.w.values = src.previous.w.values;
  dst.weight.u.values = src.weight.u.values;
  dst.weight.v.values = src.weight.v.values;
  dst.weight.w.values = src.weight.w.values;
  dst.cell_types = src.cell_types;
  dst.phi.values = src.phi.values;
  dst.volume_fraction.values = src.volume_fraction.values;
}

void sync_vof_halo_in_process(MacGrid &dst, const MacGrid &src, bool dst_left) {
  const int n = dst.cells.ny;
  const int half = n / 2;
  const int src_first = dst_left ? halo : half - halo;
  const int dst_first = dst_left ? half : 0;
  for (int k = 0; k < n; ++k)
    for (int j = 0; j < n; ++j)
      for (int off = 0; off < halo; ++off)
        dst.volume_fraction(dst_first + off, j, k) =
            src.volume_fraction(src_first + off, j, k);
}

void sync_velocity_halo_in_process(MacGrid &dst, const MacGrid &src,
                                   bool dst_left) {
  const int n = dst.cells.ny;
  const int half = n / 2;
  const auto copy_field = [&](Field3D &d, const Field3D &s, bool normal) {
    const int src_first = dst_left ? halo + normal : half - halo;
    const int dst_first = dst_left ? half + normal : 0;
    const int count = halo + (!dst_left && normal);
    for (int k = 0; k < d.lattice.nz; ++k)
      for (int j = 0; j < d.lattice.ny; ++j)
        for (int off = 0; off < count; ++off)
          d(dst_first + off, j, k) = s(src_first + off, j, k);
  };
  copy_field(dst.velocity.u, src.velocity.u, true);
  copy_field(dst.velocity.v, src.velocity.v, false);
  copy_field(dst.velocity.w, src.velocity.w, false);
}
}  // namespace

MultirateSimulation::MultirateSimulation(int resolution)
    : domains{std::make_unique<LocalDomain>(true, resolution),
              std::make_unique<LocalDomain>(false, resolution)} {}

void MultirateSimulation::set_transfer_mode(TransferMode mode) {
  domains[0]->set_transfer_mode(mode);
  domains[1]->set_transfer_mode(mode);
}

void MultirateSimulation::initialize_volume_fraction(
    std::array<float, 3> box_min, std::array<float, 3> box_max) {
  domains[0]->initialize_volume_fraction(box_min, box_max);
  domains[1]->initialize_volume_fraction(box_min, box_max);
}

void MultirateSimulation::initialize_volume_fraction(
    const std::function<double(double, double)> &surface_y) {
  domains[0]->initialize_volume_fraction(surface_y);
  domains[1]->initialize_volume_fraction(surface_y);
}

void MultirateSimulation::reset(const Particles &particles) {
  const auto mode = transfer_mode();
  MultirateSimulation next(domains[0]->resolution());
  next.set_transfer_mode(mode);
  for (auto &domain : next.domains) domain->reset(particles);
  domains.swap(next.domains);
  time = 0;
}

void MultirateSimulation::prepare_projection(LocalDomain &local,
                                             const LocalDomain &peer) {
  auto &sim = local.simulation;
  const auto saved_vof = sim.grid.volume_fraction.values;
  const auto ghosts = nearby_markers(peer.particles(), peer.ids(), peer.is_left,
                                     sim.grid.cells.spacing);
  const auto deposits =
      deposition_markers(local.particles(), local.ids(), ghosts, local.is_left);
  sim.grid.clear();
  sim.grid.volume_fraction.values = saved_vof;
  sim.scatter_particles(deposits);
  const bool use_plic =
      sim.transfer_mode == TransferMode::apic &&
      (std::ranges::any_of(sim.grid.volume_fraction.values,
                           [](float f) { return f > 0.0f; }) ||
       std::ranges::any_of(peer.simulation.grid.volume_fraction.values,
                           [](float f) { return f > 0.0f; }));
  if (use_plic) {
    sync_vof_halo_in_process(sim.grid, peer.simulation.grid, local.is_left);
    std::vector<PlicPlane> planes;
    reconstruct_plic(sim.grid.volume_fraction, planes, sim.grid.phi,
                     sim.grid.cell_types);
    fill_unsupported_active_faces(sim.grid, 2);
  }
  sim.grid.enforce_walls();
  save_pre_force_velocity(sim.grid);
}

MultirateWindowResult MultirateSimulation::advance(double duration_seconds,
                                                   double left_limit,
                                                   double right_limit,
                                                   int max_iterations,
                                                   double pressure_tolerance) {
  const double end = time + duration_seconds;
  if (!(end > time) || !std::isfinite(end))
    throw std::invalid_argument(
        "Multirate window must advance the finite clock");
  const std::array schedules{WindowSchedule(0, duration_seconds, left_limit),
                             WindowSchedule(0, duration_seconds, right_limit)};
  auto intervals = interface_intervals(schedules);

  if (max_iterations <= 0 || !(pressure_tolerance > 0) ||
      !std::isfinite(pressure_tolerance))
    throw std::invalid_argument("Invalid multirate convergence controls");
  const int n = domains[0]->resolution();
  const int half = n / 2;
  const float h = domains[0]->simulation.grid.cells.spacing;
  const std::size_t seam_size = std::size_t(n) * n;
  FaceValues velocity(seam_size, 0.0f);
  for (int k = 0; k < n; ++k)
    for (int j = 0; j < n; ++j)
      velocity[k * n + j] = domains[0]->simulation.grid.velocity.u(half, j, k);
  const double damping =
      0.5 *
      std::min(1.0, 3.0 / std::max(schedules[0].size(), schedules[1].size()));
  std::vector<double> previous_residual(seam_size, 0.0);
  bool has_previous_residual = false;
  bool constrain_net_flux = false;
  double relaxation = damping;

  // The window-start deposition, reference mass and initial sealed status
  // depend only on the accepted boundary state. Prepare them once and reuse
  // trial buffers across iterations.
  Domains start{std::make_unique<LocalDomain>(*domains[0]),
                std::make_unique<LocalDomain>(*domains[1])};
  prepare_projection(*start[0], *start[1]);
  prepare_projection(*start[1], *start[0]);
  double reference_mass = 1;
  {
    std::size_t wet = 0, markers = 0;
    bool sealed_start = false;
    const std::size_t domain_cells = std::size_t(half) * n * n;
    for (const auto &domain : start) {
      const auto &grid = domain->simulation.grid;
      markers += domain->particles().size();
      std::size_t domain_wet = 0;
      const int begin = domain->is_left ? 0 : halo;
      visit_columns(begin, half, grid.cells, [&](int x, int j, int k) {
        domain_wet +=
            grid.cell_types[grid.cells.index(x, j, k)] == CellType::fluid;
      });
      wet += domain_wet;
      sealed_start |= domain_wet == domain_cells;
    }
    if (wet) reference_mass = double(markers) / wet;
    if (sealed_start) {
      constrain_net_flux = true;
      enforce_zero_sum(velocity);
    }
  }
  const bool use_plic =
      transfer_mode() == TransferMode::apic &&
      (std::ranges::any_of(start[0]->simulation.grid.volume_fraction.values,
                           [](float f) { return f > 0.0f; }) ||
       std::ranges::any_of(start[1]->simulation.grid.volume_fraction.values,
                           [](float f) { return f > 0.0f; }));
  if (pressure_density(transfer_mode()) == PressureDensity::uniform)
    reference_mass = 1.0;

  Domains trial{std::make_unique<LocalDomain>(*start[0]),
                std::make_unique<LocalDomain>(*start[1])};
  std::array<std::vector<float>, 2> before_x, advected_x;
  // Cache each substep's kinematic pressure across iterations of this window
  // to warm-start CG while keeping every window independent of prior windows.
  std::array<std::vector<std::vector<float>>, 2> previous_pressure{
      std::vector<std::vector<float>>(schedules[0].size()),
      std::vector<std::vector<float>>(schedules[1].size())};

  MultirateWindowResult result;
  for (int iteration = 1; iteration <= max_iterations; ++iteration) {
    result = {};
    result.iterations = iteration;
    result.local_steps = {schedules[0].size(), schedules[1].size()};
    std::array<double, 2> side_volume{};
    if (iteration > 1) {
      for (int side = 0; side < 2; ++side) {
        trial[side]->simulation.particles = start[side]->simulation.particles;
        trial[side]->particle_ids = start[side]->particle_ids;
        copy_prepared_grid(trial[side]->simulation.grid,
                           start[side]->simulation.grid);
      }
    }
    std::array<std::vector<SeamProjectionResult>, 2> traces;
    std::array<float, 2> latest_dt{};
    double segment_start = 0;
    bool trial_sealed = false;
    bool restart_constrained = false;
    for (std::size_t i = 0; i < intervals.size(); ++i) {
      std::array<bool, 2> starts{};
      for (int side = 0; side < 2; ++side) {
        starts[side] =
            i == 0 || intervals[i - 1].step[side] != intervals[i].step[side];
        if (i > 0 && starts[side])
          prepare_projection(*trial[side], *trial[1 - side]);
      }
      for (int side = 0; side < 2; ++side) {
        if (!starts[side]) continue;
        auto &local = *trial[side];
        auto &sim = local.simulation;
        const auto step = schedules[side][intervals[i].step[side]];
        const float dt =
            static_cast<float>(step.end_seconds - step.start_seconds);
        if (!(dt > 0 && std::isfinite(dt))) return result;
        latest_dt[side] = dt;
        for (const float u : velocity)
          side_volume[side] += double(u) * (h * h) * step.duration_seconds();
        sim.apply_gravity(dt);
        sim.grid.enforce_walls();
        const std::size_t step_index = intervals[i].step[side];
        auto &cached_pressure = previous_pressure[side][step_index];
        const bool warm_start = !cached_pressure.empty();
        if (warm_start) sim.grid.pressure.values = cached_pressure;
        std::vector<PlicPlane> plic_planes;
        if (use_plic) {
          reconstruct_plic(sim.grid.volume_fraction, plic_planes, sim.grid.phi,
                           sim.grid.cell_types);
        }
        auto projected = project_with_seam_velocity(
            sim.grid, local.is_left, dt, velocity, reference_mass, warm_start,
            sim.transfer_mode, plic_planes);
        trial_sealed |= projected.sealed;
        result.max_divergence =
            std::max(result.max_divergence, projected.max_divergence);
        if (!projected.converged) {
          if (projected.sealed && !constrain_net_flux) {
            restart_constrained = true;
            break;
          }
          return result;
        }
        if (use_plic) extrapolate_air_velocity(sim.grid, 2);
        cached_pressure = sim.grid.pressure.values;
        traces[side].push_back(std::move(projected));
      }
      if (restart_constrained) break;
      for (int side = 0; side < 2; ++side) {
        if (!starts[side]) continue;
        auto &local = *trial[side];
        auto &sim = local.simulation;
        apply_donor_increment(sim.grid, trial[1 - side]->simulation.grid,
                              local.is_left,
                              latest_dt[side] / latest_dt[1 - side]);
        sim.transfer_grid_to_particles(
            timestep_flip_ratio(sim.flip_ratio, latest_dt[side]));
      }

      const double segment_end =
          std::min(schedules[0][intervals[i].step[0]].end_seconds,
                   schedules[1][intervals[i].step[1]].end_seconds);
      const float seg_dt = static_cast<float>(segment_end - segment_start);
      if (use_plic && seg_dt > 0.0f) {
        auto &left_grid = trial[0]->simulation.grid;
        auto &right_grid = trial[1]->simulation.grid;
        sync_velocity_halo_in_process(left_grid, right_grid, true);
        sync_velocity_halo_in_process(right_grid, left_grid, false);
        const double global_max_cfl =
            std::max(plic_detail::max_face_cfl(left_grid.velocity, seg_dt,
                                               left_grid.cells.spacing),
                     plic_detail::max_face_cfl(right_grid.velocity, seg_dt,
                                               right_grid.cells.spacing));
        const int substeps = plic_detail::substep_count(global_max_cfl);
        const float sub_dt = seg_dt / static_cast<float>(substeps);
        for (int sub = 0; sub < substeps; ++sub) {
          sync_vof_halo_in_process(left_grid, right_grid, true);
          sync_vof_halo_in_process(right_grid, left_grid, false);
          const int sweep_idx = static_cast<int>(i) + sub;
          advect_volume_fraction_plic(left_grid.volume_fraction,
                                      left_grid.velocity, sub_dt, sweep_idx, 0,
                                      half, /*forced_substeps=*/1);
          advect_volume_fraction_plic(right_grid.volume_fraction,
                                      right_grid.velocity, sub_dt, sweep_idx,
                                      halo, halo + half,
                                      /*forced_substeps=*/1);
        }
      }
      // Handoff is at a common advection boundary. A marker gets a FLIP
      // velocity update only when its current owner's next local step begins.
      for (int side = 0; side < 2; ++side)
        before_x[side].assign(trial[side]->particles().x.begin(),
                              trial[side]->particles().x.end());
      for (auto &local : trial) {
        local->simulation.advect_particles(seg_dt);
      }
      bool any_crossing = false;
      for (int side = 0; side < 2 && !any_crossing; ++side) {
        const bool left_side = side == 0;
        any_crossing = std::ranges::any_of(
            trial[side]->particles().x, [left_side](float x) {
              return !std::isfinite(x) || (x < seam_x) != left_side;
            });
      }
      if (any_crossing)
        for (int side = 0; side < 2; ++side)
          advected_x[side].assign(trial[side]->particles().x.begin(),
                                  trial[side]->particles().x.end());
      for (auto &local : trial)
        local->simulation.collide_with_box({0.0f, 0.0f, 0.0f},
                                           {1.0f, 1.0f, 1.0f});
      if (any_crossing) {
        auto migration =
            migrate_timed_markers({trial[0]->particles(), trial[0]->ids(),
                                   before_x[0], advected_x[0]},
                                  {trial[1]->particles(), trial[1]->ids(),
                                   before_x[1], advected_x[1]},
                                  time + segment_start, time + segment_end);
        result.crossings += migration.crossings.size();
        for (const auto &crossing : migration.crossings) {
          const double sign = crossing.to_left ? -1 : 1;
          result.advected_momentum_per_marker_mass[0] +=
              sign * crossing.marker.vx;
          result.advected_momentum_per_marker_mass[1] +=
              sign * crossing.marker.vy;
          result.advected_momentum_per_marker_mass[2] +=
              sign * crossing.marker.vz;
        }
        trial[0]->simulation.particles = std::move(migration.left.particles);
        trial[0]->particle_ids = std::move(migration.left.ids);
        trial[1]->simulation.particles = std::move(migration.right.particles);
        trial[1]->particle_ids = std::move(migration.right.ids);
      }
      segment_start = segment_end;
    }

    if (restart_constrained) {
      constrain_net_flux = true;
      enforce_zero_sum(velocity);
      relaxation = damping;
      has_previous_residual = false;
      continue;
    }

    result.volume_mismatch_m3 = std::abs(side_volume[0] - side_volume[1]);
    // The shared trace is constant over the window, so enforce traction
    // continuity in that same temporal basis. Comparing each coarse step
    // pointwise against several fine steps would constrain time variation
    // that the common trace cannot represent.
    std::vector<double> impulse_jump(seam_size, 0.0);
    for (const auto &interval : intervals) {
      const auto &left = traces[0][interval.step[0]];
      const auto &right = traces[1][interval.step[1]];
      // When one side is sealed and the other is anchored to air, align the
      // sealed side's seam pressure to the unsealed side's gauge before
      // integrating pressure impulse.
      double left_shift = 0, right_shift = 0;
      if (left.sealed != right.sealed) {
        const double jump = mean_pressure_jump(left, right);
        if (left.sealed)
          left_shift = -jump;
        else
          right_shift = jump;
      }
      for (std::size_t f = 0; f < velocity.size(); ++f) {
        result.volume_m3 += double(velocity[f]) * double(h) * h * interval.dt;
        if (left.wet[f] && right.wet[f])
          result.pressure_impulse_n_s +=
              0.5 *
              ((double(left.specific_pressure[f]) + left_shift) +
               (double(right.specific_pressure[f]) + right_shift)) *
              h * h * interval.dt;
        impulse_jump[f] +=
            (double(left.specific_pressure[f]) - right.specific_pressure[f]) *
            interval.dt;
      }
    }
    if (trial_sealed) {
      // A sealed subdomain's pressure is determined up to a constant gauge,
      // which is the Lagrange multiplier of the zero net-flux constraint.
      const double mean_impulse =
          std::accumulate(impulse_jump.begin(), impulse_jump.end(), 0.0) /
          impulse_jump.size();
      for (double &jump : impulse_jump) jump -= mean_impulse;
      if (!constrain_net_flux) {
        constrain_net_flux = true;
        has_previous_residual = false;
        relaxation = damping;
      }
    }
    for (std::size_t f = 0; f < velocity.size(); ++f) {
      if (!std::isfinite(impulse_jump[f])) return result;
      result.interface_pressure_residual =
          std::max(result.interface_pressure_residual,
                   std::abs(impulse_jump[f]) / duration_seconds);
    }
    if (result.interface_pressure_residual <= pressure_tolerance) {
      const auto &left_last = traces[0].back();
      const auto &right_last = traces[1].back();
      if (left_last.sealed || right_last.sealed) {
        const double jump = mean_pressure_jump(left_last, right_last);
        if (left_last.sealed && right_last.sealed) {
          shift_owned_pressure(trial[0]->simulation.grid, true, -0.5 * jump);
          shift_owned_pressure(trial[1]->simulation.grid, false, 0.5 * jump);
        } else if (left_last.sealed) {
          shift_owned_pressure(trial[0]->simulation.grid, true, -jump);
        } else {
          shift_owned_pressure(trial[1]->simulation.grid, false, jump);
        }
      }
      domains.swap(trial);
      time = end;
      result.accepted = true;
      result.duration_seconds = duration_seconds;
      return result;
    }
    if (has_previous_residual) {
      // Vector Aitken relaxation accelerates slowly decaying pressure modes.
      // Bound the extrapolation because marker motion can change the operator.
      double numerator = 0, denominator = 0;
      for (std::size_t f = 0; f < velocity.size(); ++f) {
        const double change = impulse_jump[f] - previous_residual[f];
        numerator -= previous_residual[f] * change;
        denominator += change * change;
      }
      relaxation = denominator > 0
                       ? std::clamp(relaxation * numerator / denominator,
                                    damping * 0.25, damping * 32)
                       : damping;
    }
    previous_residual = impulse_jump;
    has_previous_residual = true;
    for (std::size_t f = 0; f < velocity.size(); ++f)
      velocity[f] =
          static_cast<float>(velocity[f] + relaxation * impulse_jump[f]);
    if (constrain_net_flux) enforce_zero_sum(velocity);
  }
  return result;
}

MultirateWindowResult MultirateSimulation::advance_with_retry(
    double duration_seconds, double left_limit, double right_limit,
    int max_iterations, double pressure_tolerance) {
  MultirateWindowResult result;
  for (int attempt = 0; attempt < 4; ++attempt) {
    result = advance(duration_seconds, left_limit, right_limit, max_iterations,
                     pressure_tolerance);
    if (result.accepted) return result;
    duration_seconds *= 0.5;
    left_limit *= 0.5;
    right_limit *= 0.5;
    if (!(time + duration_seconds > time)) break;
  }
  return result;
}

}  // namespace flip
