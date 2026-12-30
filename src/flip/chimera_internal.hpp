#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "deposited_mass_projection.hpp"
#include "flip/chimera.hpp"
#include "flip/plic.hpp"
#include "flip/vorticity.hpp"
#include "sim/sampling.hpp"
#include "step_stages.hpp"

namespace flip::chimera_detail {

// Half-cell offset used for cell centers, outward fringe sampling, and
// solid-wall particle collision padding.
inline constexpr float half_cell = 0.5f;
// Six faces per Cartesian cell when averaging deposited face mass.
inline constexpr double faces_per_cell = 6.0;
// Fractional cell margin keeping handed-off markers strictly inside the
// receiving domain box.
inline constexpr float handoff_clamp_epsilon_cells = 1e-4f;
// Packed world-space marker payload: {x, y, z, vx, vy, vz, c_u[0..2],
// c_v[0..2], c_w[0..2], liquid volume in donor-cell units}.
inline constexpr std::size_t marker_packet_floats = 16;
// A fringe marker represents one of eight samples per donor cell.
inline constexpr float fringe_marker_volume = 1.0f / 8.0f;
// Convergence reduction payload: {max_velocity_change, max_pressure_jump,
// wet_state_changed}.
inline constexpr std::size_t convergence_metric_count = 3;
// Dyadic spatial and temporal refinement ratio between consecutive nested
// Chimera levels.
inline constexpr int refinement_step_ratio = 2;
// Relative cell tolerance avoiding spurious extra-cell expansion when snapping
// aligned refinement bounds to parent cell boundaries.
inline constexpr double boundary_snap_epsilon = 1e-6;

inline void validate_chimera_options(const ChimeraOptions &options) {
  for (float g : options.world_gravity) {
    if (!std::isfinite(g))
      throw std::invalid_argument("World gravity must be finite");
  }
  if (!std::isfinite(options.flip_ratio) || options.flip_ratio < 0.0f ||
      options.flip_ratio > 1.0f)
    throw std::invalid_argument("FLIP ratio must be in [0, 1]");
  if (options.max_iterations <= 0)
    throw std::invalid_argument("Max iterations must be positive");
  if (!std::isfinite(options.relaxation) || options.relaxation <= 0.0f ||
      options.relaxation > 1.0f)
    throw std::invalid_argument("Relaxation must be in (0, 1]");
  if (!std::isfinite(options.velocity_tolerance) ||
      options.velocity_tolerance < 0.0f)
    throw std::invalid_argument("Velocity tolerance must be non-negative");
  if (!std::isfinite(options.pressure_tolerance) ||
      options.pressure_tolerance < 0.0f)
    throw std::invalid_argument("Pressure tolerance must be non-negative");
}

inline std::array<float, 3> sample_staggered_local(
    const sim::StaggeredFaces &faces, std::array<float, 3> local) {
  const auto sample_component = [&](const Field3D &field,
                                    std::array<float, 3> offset) {
    const float h = field.lattice.spacing;
    const auto x = sim::clamped_axis(
        (local[0] - field.lattice.origin[0]) / h - offset[0], field.lattice.nx);
    const auto y = sim::clamped_axis(
        (local[1] - field.lattice.origin[1]) / h - offset[1], field.lattice.ny);
    const auto z = sim::clamped_axis(
        (local[2] - field.lattice.origin[2]) / h - offset[2], field.lattice.nz);
    const int row = field.lattice.nx;
    const int plane = row * field.lattice.ny;
    const int base = (z.lower * field.lattice.ny + y.lower) * row + x.lower;
    return sim::trilinear(field.values.data(), base, row, plane, x.fraction,
                          y.fraction, z.fraction);
  };
  return {
      sample_component(faces.u, sim::StaggeredFaces::x_offset),
      sample_component(faces.v, sim::StaggeredFaces::y_offset),
      sample_component(faces.w, sim::StaggeredFaces::z_offset),
  };
}

inline float sample_cell_centered_local(const Field3D &field,
                                        std::array<float, 3> local) {
  const float h = field.lattice.spacing;
  const auto x = sim::clamped_axis(
      (local[0] - field.lattice.origin[0]) / h - half_cell, field.lattice.nx);
  const auto y = sim::clamped_axis(
      (local[1] - field.lattice.origin[1]) / h - half_cell, field.lattice.ny);
  const auto z = sim::clamped_axis(
      (local[2] - field.lattice.origin[2]) / h - half_cell, field.lattice.nz);
  const int row = field.lattice.nx;
  const int plane = row * field.lattice.ny;
  const int base = (z.lower * field.lattice.ny + y.lower) * row + x.lower;
  return sim::trilinear(field.values.data(), base, row, plane, x.fraction,
                        y.fraction, z.fraction);
}

inline float sample_fringe_pressure(const Field3D &pressure,
                                    std::array<float, 3> position,
                                    std::span<const CellType> cell_types,
                                    std::array<float, 3> gravity) {
  if (cell_types.empty()) return sample_cell_centered_local(pressure, position);
  const auto &lat = pressure.lattice;
  const float h = lat.spacing;
  std::array<sim::AxisStencil, 3> stencil;
  const std::array dims{lat.nx, lat.ny, lat.nz};
  std::array<int, 3> containing_cell;
  for (int axis = 0; axis < 3; ++axis) {
    const float offset = (position[axis] - lat.origin[axis]) / h;
    stencil[axis] = sim::clamped_axis(offset - half_cell, dims[axis]);
    containing_cell[axis] =
        std::clamp(static_cast<int>(offset), 0, dims[axis] - 1);
  }
  if (cell_types[lat.index(containing_cell[0], containing_cell[1],
                           containing_cell[2])] != CellType::fluid)
    return 0.0f;

  // Interpolate the pressure relative to the hydrostatic field. Extending
  // each wet sample by dp/dx = gravity preserves an affine hydrostatic
  // pressure even at a free surface, where air cells store zero pressure.
  double sum = 0.0, total_weight = 0.0;
  for (int k = 0; k < 2; ++k) {
    for (int j = 0; j < 2; ++j) {
      for (int i = 0; i < 2; ++i) {
        const std::array corners{i, j, k};
        std::array<int, 3> cell;
        double weight = 1.0;
        for (int axis = 0; axis < 3; ++axis) {
          const auto [lower, fraction] = stencil[axis];
          cell[axis] = std::min(lower + corners[axis], dims[axis] - 1);
          weight *= corners[axis] ? fraction : 1.0 - fraction;
        }
        const auto idx = lat.index(cell[0], cell[1], cell[2]);
        if (cell_types[idx] != CellType::fluid) continue;
        const auto center = lat.position(cell[0], cell[1], cell[2],
                                         {half_cell, half_cell, half_cell});
        double value = pressure.values[idx];
        for (int axis = 0; axis < 3; ++axis)
          value += double(gravity[axis]) * (position[axis] - center[axis]);
        sum += weight * value;
        total_weight += weight;
      }
    }
  }
  return static_cast<float>(sum / total_weight);
}

inline Field3D &face_field(sim::StaggeredFaces &faces, int axis) {
  if (axis == 0) return faces.u;
  if (axis == 1) return faces.v;
  return faces.w;
}

inline const Field3D &face_field(const sim::StaggeredFaces &faces, int axis) {
  if (axis == 0) return faces.u;
  if (axis == 1) return faces.v;
  return faces.w;
}

inline std::array<float, 3> face_offset(int axis) {
  if (axis == 0) return sim::StaggeredFaces::x_offset;
  if (axis == 1) return sim::StaggeredFaces::y_offset;
  return sim::StaggeredFaces::z_offset;
}

inline std::array<std::array<float, 3>, 3> particle_affine(
    const Particles &particles, std::size_t index) {
  if (particles.c_ux.empty()) return {};
  return {
      std::array<float, 3>{particles.c_ux[index], particles.c_uy[index],
                           particles.c_uz[index]},
      std::array<float, 3>{particles.c_vx[index], particles.c_vy[index],
                           particles.c_vz[index]},
      std::array<float, 3>{particles.c_wx[index], particles.c_wy[index],
                           particles.c_wz[index]},
  };
}

inline void append_particle(
    Particles &particles, std::array<float, 3> pos, std::array<float, 3> vel,
    const std::array<std::array<float, 3>, 3> &affine = {}) {
  particles.x.push_back(pos[0]);
  particles.y.push_back(pos[1]);
  particles.z.push_back(pos[2]);
  particles.vx.push_back(vel[0]);
  particles.vy.push_back(vel[1]);
  particles.vz.push_back(vel[2]);
  particles.c_ux.push_back(affine[0][0]);
  particles.c_uy.push_back(affine[0][1]);
  particles.c_uz.push_back(affine[0][2]);
  particles.c_vx.push_back(affine[1][0]);
  particles.c_vy.push_back(affine[1][1]);
  particles.c_vz.push_back(affine[1][2]);
  particles.c_wx.push_back(affine[2][0]);
  particles.c_wy.push_back(affine[2][1]);
  particles.c_wz.push_back(affine[2][2]);
}

inline bool inside_box(const ChimeraDomainSpec &spec,
                       std::array<float, 3> local, float margin = 0.0f) {
  const auto &lat = spec.lattice;
  const float lx = lat.nx * lat.spacing;
  const float ly = lat.ny * lat.spacing;
  const float lz = lat.nz * lat.spacing;
  return local[0] >= lat.origin[0] + margin &&
         local[0] <= lat.origin[0] + lx - margin &&
         local[1] >= lat.origin[1] + margin &&
         local[1] <= lat.origin[1] + ly - margin &&
         local[2] >= lat.origin[2] + margin &&
         local[2] <= lat.origin[2] + lz - margin;
}

inline bool has_plic_volume(const Simulation &sim) {
  return sim.transfer_mode == TransferMode::apic &&
         std::ranges::any_of(sim.grid.volume_fraction.values,
                             [](float f) { return f > 0.0f; });
}

inline void deposit_fringe_volume(Field3D &f, std::array<float, 3> pos,
                                  float donor_spacing,
                                  float donor_cell_fraction) {
  if (donor_cell_fraction == 0.0f) return;
  const auto &lat = f.lattice;
  const auto cell = [&](int axis, int count) {
    return std::clamp(
        static_cast<int>((pos[axis] - lat.origin[axis]) / lat.spacing), 0,
        count - 1);
  };
  // Convert from donor cell volumes to receiver cell volumes. This marker
  // estimate wets the receiver. PLIC here computes only interior face fluxes.
  const double ratio = double(donor_spacing) / lat.spacing;
  const double incoming = donor_cell_fraction * ratio * ratio * ratio;
  auto &frac = f(cell(0, lat.nx), cell(1, lat.ny), cell(2, lat.nz));
  frac = static_cast<float>(std::clamp(double(frac) + incoming, 0.0, 1.0));
}

inline double mean_wet_mass(const MacGrid &grid) {
  const int nx = grid.cells.nx;
  const int ny = grid.cells.ny;
  const int nz = grid.cells.nz;
  double total_mass = 0.0;
  std::size_t wet_cells = 0;
  for (int k = 0; k < nz; ++k) {
    for (int j = 0; j < ny; ++j) {
      for (int i = 0; i < nx; ++i) {
        if (grid.cell_types[grid.cells.index(i, j, k)] != CellType::fluid)
          continue;
        total_mass += (double(grid.weight.u(i, j, k)) +
                       double(grid.weight.u(i + 1, j, k)) +
                       double(grid.weight.v(i, j, k)) +
                       double(grid.weight.v(i, j + 1, k)) +
                       double(grid.weight.w(i, j, k)) +
                       double(grid.weight.w(i, j, k + 1))) /
                      faces_per_cell;
        ++wet_cells;
      }
    }
  }
  return wet_cells > 0 ? total_mass / double(wet_cells) : 1.0;
}

struct BoundaryCache {
  std::vector<ChimeraFringeFace> fringes;
  std::array<std::vector<std::size_t>, 3> solid_wall_indices;
};

inline BoundaryCache build_boundary_cache(
    std::span<const ChimeraDomainSpec> all_specs, int receiver_index) {
  BoundaryCache cache;
  const auto &receiver = all_specs[receiver_index];
  const sim::StaggeredFaces dummy_faces(receiver.lattice);
  const auto &cells = receiver.lattice;
  for (int axis = 0; axis < 3; ++axis) {
    const auto &field = face_field(dummy_faces, axis);
    const auto offset = face_offset(axis);
    const std::array<int, 3> dims{field.lattice.nx, field.lattice.ny,
                                  field.lattice.nz};
    const int boundary_max = (axis == 0   ? cells.nx
                              : axis == 1 ? cells.ny
                                          : cells.nz);
    for (int k = 0; k < dims[2]; ++k) {
      for (int j = 0; j < dims[1]; ++j) {
        for (int i = 0; i < dims[0]; ++i) {
          const int coord = (axis == 0 ? i : axis == 1 ? j : k);
          if (coord != 0 && coord != boundary_max) continue;
          const auto local_pos = field.lattice.position(i, j, k, offset);
          const auto world_pos = receiver.transform.point_to_world(local_pos);
          int donor_index = -1;
          std::array<float, 3> donor_local{};
          for (int p = 0; p < static_cast<int>(all_specs.size()); ++p) {
            if (p == receiver_index) continue;
            const auto candidate =
                all_specs[p].transform.point_to_local(world_pos);
            if (inside_box(all_specs[p], candidate)) {
              donor_index = p;
              donor_local = candidate;
              break;
            }
          }
          if (donor_index >= 0) {
            const auto &donor = all_specs[donor_index];
            std::array<float, 3> local_normal{0.0f, 0.0f, 0.0f};
            local_normal[axis] = (coord == 0) ? -1.0f : 1.0f;
            const auto world_normal =
                receiver.transform.vector_to_world(local_normal);
            const auto donor_normal =
                donor.transform.vector_to_local(world_normal);
            const float rh = cells.spacing;
            const float dh = donor.lattice.spacing;
            std::array<float, 3> sample_pos{
                donor_local[0] + half_cell * dh * donor_normal[0],
                donor_local[1] + half_cell * dh * donor_normal[1],
                donor_local[2] + half_cell * dh * donor_normal[2],
            };
            float pressure_distance_m = half_cell * (rh + dh);
            if (!inside_box(donor, sample_pos)) {
              sample_pos = donor_local;
              pressure_distance_m = half_cell * rh;
            }
            cache.fringes.push_back({axis, i, j, k, donor_index, world_pos,
                                     sample_pos, pressure_distance_m});
          } else {
            cache.solid_wall_indices[axis].push_back(field.index(i, j, k));
          }
        }
      }
    }
  }
  return cache;
}

inline BoundaryCache build_boundary_cache(const ChimeraDomainSpec &receiver,
                                          const ChimeraDomainSpec &donor) {
  const std::array<ChimeraDomainSpec, 2> pair{receiver, donor};
  return build_boundary_cache(pair, 0);
}

inline void run_chimera_substep(
    Simulation &sim, std::span<const ChimeraDomainSpec> all_specs,
    int domain_index, const ChimeraOptions &options,
    const BoundaryCache &boundary, float dt, bool warm_start,
    const std::vector<float> &fringe_normal_velocity,
    const std::vector<float> &fringe_pressure, Particles &exited_to_partner,
    std::vector<BoundaryPressureBC> &dirichlet_scratch) {
  const auto &local_spec = all_specs[domain_index];
  auto &grid = sim.grid;
  if (sim.particles.size() == 0) {
    auto volume_fraction = std::move(grid.volume_fraction.values);
    grid.clear();
    grid.volume_fraction.values = std::move(volume_fraction);
    return;
  }
  const auto &lat = grid.cells;
  const int nx = lat.nx, ny = lat.ny, nz = lat.nz;

  // 1. Particle-to-grid transfer in local frame + snapshot pre-force velocity.
  const bool use_plic = has_plic_volume(sim);
  std::vector<PlicPlane> plic_planes;
  sim.transfer_particles_to_grid();
  if (use_plic) {
    reconstruct_plic(grid.volume_fraction, plic_planes, grid.phi,
                     grid.cell_types);
    fill_unsupported_active_faces(grid, 2);
  }
  save_pre_force_velocity(grid);

  // 2. Apply world gravity rotated into this domain's local frame.
  const auto g_local =
      local_spec.transform.vector_to_local(options.world_gravity);
  const std::array<int, 3> cell_strides{1, nx, nx * ny};
  for (int axis = 0; axis < 3; ++axis) {
    const float g_dt = g_local[axis] * dt;
    if (g_dt == 0.0f) continue;
    auto &vel = face_field(grid.velocity, axis);
    const auto &wt = face_field(grid.weight, axis);
    if (!use_plic) {
      for (std::size_t idx = 0; idx < vel.values.size(); ++idx)
        if (wt.values[idx] > 0.0f) vel.values[idx] += g_dt;
    } else {
      const int stride = cell_strides[axis];
      for (int k = (axis == 2); k < nz; ++k) {
        for (int j = (axis == 1); j < ny; ++j) {
          for (int i = (axis == 0); i < nx; ++i) {
            const auto cell = grid.pressure.index(i, j, k);
            if (grid.cell_types[cell] == CellType::fluid ||
                grid.cell_types[cell - stride] == CellType::fluid ||
                wt(i, j, k) > 0.0f)
              vel(i, j, k) += g_dt;
          }
        }
      }
    }
  }

  // 2b. Optional vorticity confinement on interior fluid cells.
  if (sim.vorticity_confinement > 0.0f)
    apply_vorticity_confinement(grid, dt, sim.vorticity_confinement);

  // 3. Zero only precomputed solid-wall boundary faces.
  for (int axis = 0; axis < 3; ++axis) {
    auto &vel = face_field(grid.velocity, axis);
    for (const std::size_t idx : boundary.solid_wall_indices[axis])
      vel.values[idx] = 0.0f;
  }

  // 4. Prescribe interpolated normal velocities on open fringe faces where the
  // donor has fluid (finite target). Include local gravity * dt so the pressure
  // projection's hydrostatic gradient balances gravity rather than
  // double-stripping it on horizontal fringes. When the donor is air (NaN),
  // leave the local deposited velocity intact so fluid can flow freely into the
  // empty partner domain under the Dirichlet p = 0 BC.
  const auto &fringes = boundary.fringes;
  for (std::size_t f = 0; f < fringes.size(); ++f) {
    if (!std::isfinite(fringe_normal_velocity[f])) continue;
    const auto &face = fringes[f];
    face_field(grid.velocity, face.axis)(face.i, face.j, face.k) =
        fringe_normal_velocity[f] + g_local[face.axis] * dt;
    face_field(grid.previous, face.axis)(face.i, face.j, face.k) =
        fringe_normal_velocity[f];
  }

  // 5. Pressure projection with implicit Dirichlet pressure BCs on open
  // fringe faces, warm-started when iterating.
  const std::size_t wet_count = std::count(
      grid.cell_types.begin(), grid.cell_types.end(), CellType::fluid);
  if (wet_count > 0) {
    dirichlet_scratch.clear();
    dirichlet_scratch.reserve(fringes.size());
    for (std::size_t f = 0; f < fringes.size(); ++f) {
      const auto &face = fringes[f];
      dirichlet_scratch.push_back({face.axis, face.i, face.j, face.k,
                                   fringe_pressure[f],
                                   face.pressure_distance_m});
    }
    const auto density = pressure_density(sim.transfer_mode);
    const double ref_mass =
        density == PressureDensity::uniform ? 1.0 : mean_wet_mass(grid);
    if (!project_deposited_mass(grid, dt, 0, nx, ref_mass, warm_start,
                                dirichlet_scratch, density, plic_planes))
      throw std::runtime_error("Chimera pressure projection did not converge");
  }

  // 6. Grid-to-particle transfer, PLIC-VOF advection, and RK4 advection.
  if (use_plic) {
    extrapolate_air_velocity(grid, 2);
    advect_volume_fraction_plic(grid.volume_fraction, grid.velocity, dt, 0);
  }
  sim.transfer_grid_to_particles(sim.flip_ratio);
  sim.advect_particles(dt);

  // 7. Solid-wall collisions and open-fringe exit parking.
  const float h = lat.spacing;
  const float pad = half_cell * h;
  const std::array<float, 3> lower{lat.origin[0] + pad, lat.origin[1] + pad,
                                   lat.origin[2] + pad};
  const std::array<float, 3> upper{lat.origin[0] + nx * h - pad,
                                   lat.origin[1] + ny * h - pad,
                                   lat.origin[2] + nz * h - pad};

  for (std::size_t p = 0; p < exited_to_partner.size(); ++p) {
    exited_to_partner.vx[p] += g_local[0] * dt;
    exited_to_partner.vy[p] += g_local[1] * dt;
    exited_to_partner.vz[p] += g_local[2] * dt;
    exited_to_partner.x[p] += exited_to_partner.vx[p] * dt;
    exited_to_partner.y[p] += exited_to_partner.vy[p] * dt;
    exited_to_partner.z[p] += exited_to_partner.vz[p] * dt;
  }

  Particles kept;
  for (std::size_t p = 0; p < sim.particles.size(); ++p) {
    std::array<float, 3> pos{sim.particles.x[p], sim.particles.y[p],
                             sim.particles.z[p]};
    std::array<float, 3> vel{sim.particles.vx[p], sim.particles.vy[p],
                             sim.particles.vz[p]};
    const auto affine = particle_affine(sim.particles, p);
    const auto world_pos = local_spec.transform.point_to_world(pos);
    bool in_partner = false;
    for (int d = 0; d < static_cast<int>(all_specs.size()); ++d) {
      if (d == domain_index) continue;
      if (inside_box(all_specs[d],
                     all_specs[d].transform.point_to_local(world_pos))) {
        in_partner = true;
        break;
      }
    }
    if (!inside_box(local_spec, pos) && in_partner) {
      append_particle(exited_to_partner, pos, vel, affine);
      continue;
    }
    if (!in_partner) {
      if (pos[0] < lower[0]) {
        pos[0] = lower[0];
        if (vel[0] < 0.0f) vel[0] = 0.0f;
      } else if (pos[0] > upper[0]) {
        pos[0] = upper[0];
        if (vel[0] > 0.0f) vel[0] = 0.0f;
      }
      if (pos[1] < lower[1]) {
        pos[1] = lower[1];
        if (vel[1] < 0.0f) vel[1] = 0.0f;
      } else if (pos[1] > upper[1]) {
        pos[1] = upper[1];
        if (vel[1] > 0.0f) vel[1] = 0.0f;
      }
      if (pos[2] < lower[2]) {
        pos[2] = lower[2];
        if (vel[2] < 0.0f) vel[2] = 0.0f;
      } else if (pos[2] > upper[2]) {
        pos[2] = upper[2];
        if (vel[2] > 0.0f) vel[2] = 0.0f;
      }
    }
    append_particle(kept, pos, vel, affine);
  }
  sim.particles = std::move(kept);
}

}  // namespace flip::chimera_detail
