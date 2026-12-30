#include "flip/simulation.hpp"

#include <omp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <ranges>
#include <stdexcept>
#include <utility>

#include "deposited_mass_projection.hpp"
#include "flip/parallel.hpp"
#include "flip/plic.hpp"
#include "flip/vorticity.hpp"
#include "sim/sampling.hpp"
#include "step_stages.hpp"

namespace flip {
namespace {

std::array<float, 3> sample_velocity(const sim::StaggeredFaces &velocity,
                                     float x, float y, float z) {
  const auto sample = [x, y, z](const sim::Field3D &field,
                                std::array<float, 3> offsets) {
    const float h = field.lattice.spacing;
    const auto [i, tx] = sim::clamped_axis(
        (x - field.lattice.origin[0]) / h - offsets[0], field.lattice.nx);
    const auto [j, ty] = sim::clamped_axis(
        (y - field.lattice.origin[1]) / h - offsets[1], field.lattice.ny);
    const auto [k, tz] = sim::clamped_axis(
        (z - field.lattice.origin[2]) / h - offsets[2], field.lattice.nz);
    const int row = field.lattice.nx;
    const int plane = row * field.lattice.ny;
    return sim::trilinear(field.values.data(), i + row * j + plane * k, row,
                          plane, tx, ty, tz);
  };
  return {sample(velocity.u, sim::StaggeredFaces::x_offset),
          sample(velocity.v, sim::StaggeredFaces::y_offset),
          sample(velocity.w, sim::StaggeredFaces::z_offset)};
}

sim::Lattice3D unit_cube_lattice(int resolution) {
  if (resolution < 8 || resolution % 2 != 0)
    throw std::invalid_argument(
        "Grid resolution must be an even integer at least 8");
  return {resolution, resolution, resolution, 1.0f / resolution};
}

}  // namespace

void save_pre_force_velocity(MacGrid &grid) {
  grid.previous.u.values = grid.velocity.u.values;
  grid.previous.v.values = grid.velocity.v.values;
  grid.previous.w.values = grid.velocity.w.values;
}

MacGrid::MacGrid(int resolution) : MacGrid(unit_cube_lattice(resolution)) {}

void MacGrid::clear() {
  for (auto *faces : {&velocity, &previous, &weight})
    for (auto *field : {&faces->u, &faces->v, &faces->w})
      std::ranges::fill(field->values, 0.0f);
  std::ranges::fill(pressure.values, 0.0f);
  std::ranges::fill(divergence.values, 0.0f);
  std::ranges::fill(phi.values, 3.0f * cells.spacing);
  std::ranges::fill(volume_fraction.values, 0.0f);
  std::ranges::fill(cell_types, CellType::air);
}

void MacGrid::enforce_walls() {
  for (int k = 0; k < cells.nz; ++k) {
    for (int j = 0; j < cells.ny; ++j)
      velocity.u(0, j, k) = velocity.u(cells.nx, j, k) = 0.0f;
    for (int i = 0; i < cells.nx; ++i)
      velocity.v(i, 0, k) = velocity.v(i, cells.ny, k) = 0.0f;
  }
  for (int j = 0; j < cells.ny; ++j)
    for (int i = 0; i < cells.nx; ++i)
      velocity.w(i, j, 0) = velocity.w(i, j, cells.nz) = 0.0f;
}

Simulation::Simulation(int resolution) : grid(resolution) { reset(); }

void Simulation::reset() { reset(initial); }

void Simulation::reset(const Scenario &scenario) {
  const std::array<int, 3> counts{grid.cells.nx, grid.cells.ny, grid.cells.nz};
  for (int axis = 0; axis < 3; ++axis) {
    const float origin = scenario.origin[axis], length = scenario.size[axis];
    const float domain_min = grid.cells.origin[axis];
    const float domain_max =
        domain_min + float(counts[axis]) * grid.cells.spacing;
    if (!(origin >= domain_min && length > 0 &&
          origin + length <= domain_max) ||
        !std::isfinite(scenario.velocity[axis]) || scenario.samples[axis] < 1 ||
        scenario.samples[axis] > Scenario::max_samples)
      throw std::invalid_argument("Invalid particle block");
  }
  initial = scenario;
  particles.resize(initial.count());
  const auto [nx, ny, nz] = initial.samples;
  const auto position = [&](int axis, int index) {
    return initial.origin[axis] +
           (index + 0.5f) / initial.samples[axis] * initial.size[axis];
  };
  int index = 0;
  for (int k = 0; k < nz; ++k)
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i, ++index) {
        particles.x[index] = position(0, i);
        particles.y[index] = position(1, j);
        particles.z[index] = position(2, k);
      }
  std::ranges::fill(particles.vx, initial.velocity[0]);
  std::ranges::fill(particles.vy, initial.velocity[1]);
  std::ranges::fill(particles.vz, initial.velocity[2]);
  for (auto *affine : {&particles.c_ux, &particles.c_uy, &particles.c_uz,
                       &particles.c_vx, &particles.c_vy, &particles.c_vz,
                       &particles.c_wx, &particles.c_wy, &particles.c_wz})
    std::ranges::fill(*affine, 0.0f);
  grid.clear();
  initialize_volume_fraction(
      grid.volume_fraction, initial.origin,
      {initial.origin[0] + initial.size[0], initial.origin[1] + initial.size[1],
       initial.origin[2] + initial.size[2]});
  plic_step_index_ = 0;
  vof_stale_ = false;
  timings = {};
}

void Simulation::step(float dt) {
  if (!std::isfinite(dt) || dt <= 0.0f)
    throw std::invalid_argument("Time step must be finite and positive");
  if (!(flip_ratio >= 0 && flip_ratio <= 1))
    throw std::invalid_argument("FLIP ratio must be between zero and one");
  if (!std::isfinite(vorticity_confinement) || vorticity_confinement < 0.0f)
    throw std::invalid_argument(
        "Vorticity confinement strength must be finite and non-negative");

  if (!std::ranges::all_of(gravity, [](float g) { return std::isfinite(g); }))
    throw std::invalid_argument("Gravity must be finite");

  double start = omp_get_wtime();
  if (transfer_mode == TransferMode::apic && vof_stale_) {
    const double prior_vof =
        std::accumulate(grid.volume_fraction.values.begin(),
                        grid.volume_fraction.values.end(), 0.0);
    if (prior_vof > 0.0) {
      sync_volume_fraction_from_particles(grid.volume_fraction, particles,
                                          prior_vof);
    }
    vof_stale_ = false;
  }
  const bool has_vof = std::ranges::any_of(grid.volume_fraction.values,
                                           [](float f) { return f > 0.0f; });
  const bool use_plic = transfer_mode == TransferMode::apic && has_vof;
  std::vector<PlicPlane> plic_planes;
  transfer_particles_to_grid();
  if (use_plic) {
    reconstruct_plic(grid.volume_fraction, plic_planes, grid.phi,
                     grid.cell_types);
    fill_unsupported_active_faces(grid, 2);
  }
  grid.enforce_walls();
  save_pre_force_velocity(grid);
  timings.particle_to_grid_ms = (omp_get_wtime() - start) * 1000;

  start = omp_get_wtime();
  apply_gravity(dt);
  if (vorticity_confinement > 0.0f)
    apply_vorticity_confinement(grid, dt, vorticity_confinement);
  timings.gravity_ms = (omp_get_wtime() - start) * 1000;

  start = omp_get_wtime();
  if (use_plic) {
    grid.enforce_walls();
    const auto density = pressure_density(transfer_mode);
    const double reference_mass = [&] {
      if (density == PressureDensity::uniform) return 1.0;
      const auto wet = std::ranges::count(grid.cell_types, CellType::fluid);
      const double deposited = std::accumulate(grid.weight.u.values.begin(),
                                               grid.weight.u.values.end(), 0.0);
      return deposited > 0.0 && wet ? deposited / wet : 1.0;
    }();
    if (!project_deposited_mass(grid, dt, 0, grid.cells.nx, reference_mass,
                                false, {}, density, plic_planes))
      throw std::runtime_error("Pressure projection did not converge");
    grid.enforce_walls();
    extrapolate_air_velocity(grid, 2);
  } else {
    grid.project(dt, transfer_mode);
  }
  timings.projection_ms = (omp_get_wtime() - start) * 1000;

  start = omp_get_wtime();
  if (use_plic) {
    advect_volume_fraction_plic(grid.volume_fraction, grid.velocity, dt,
                                plic_step_index_++);
  }
  transfer_grid_to_particles(flip_ratio);
  timings.grid_to_particle_ms = (omp_get_wtime() - start) * 1000;

  start = omp_get_wtime();
  if (transfer_mode == TransferMode::flip && has_vof) {
    const bool any_motion =
        std::ranges::any_of(grid.velocity.u.values,
                            [](float v) { return v != 0.0f; }) ||
        std::ranges::any_of(grid.velocity.v.values,
                            [](float v) { return v != 0.0f; }) ||
        std::ranges::any_of(grid.velocity.w.values,
                            [](float v) { return v != 0.0f; });
    if (any_motion) vof_stale_ = true;
  }
  advect_particles(dt);
  timings.advection_ms = (omp_get_wtime() - start) * 1000;
  start = omp_get_wtime();
  collide_with_box();
  timings.collisions_ms = (omp_get_wtime() - start) * 1000;
}

Diagnostics Simulation::diagnostics() const {
  particles.validate();
  Diagnostics result;
  double max_squared = 0;
#pragma omp simd reduction(max : max_squared)
  for (std::size_t i = 0; i < particles.size(); ++i) {
    const double x = particles.vx[i], y = particles.vy[i], z = particles.vz[i];
    max_squared = std::max(max_squared, x * x + y * y + z * z);
  }
  result.max_speed = std::sqrt(max_squared);
  for (auto [i, j, k] : grid.pressure.cells()) {
    if (grid.cell_types[grid.pressure.index(i, j, k)] != CellType::fluid)
      continue;
    const float divergence =
        (grid.velocity.u(i + 1, j, k) - grid.velocity.u(i, j, k) +
         grid.velocity.v(i, j + 1, k) - grid.velocity.v(i, j, k) +
         grid.velocity.w(i, j, k + 1) - grid.velocity.w(i, j, k)) /
        grid.cells.spacing;
    result.max_abs_divergence =
        std::max(result.max_abs_divergence, std::abs(divergence));
  }
  return result;
}

float Simulation::cfl_dt(float cfl_target) const {
  if (!std::isfinite(cfl_target) || !(cfl_target > 0.0f))
    throw std::invalid_argument("cfl_target must be finite and positive");
  double max_squared = 0.0;
#pragma omp simd reduction(max : max_squared)
  for (std::size_t i = 0; i < particles.size(); ++i) {
    const double x = particles.vx[i], y = particles.vy[i], z = particles.vz[i];
    max_squared = std::max(max_squared, x * x + y * y + z * z);
  }
  const double gravity_magnitude =
      std::hypot(static_cast<double>(gravity[0]), gravity[1], gravity[2]);
  if (!std::isfinite(gravity_magnitude))
    throw std::invalid_argument("Gravity must be finite");
  const double h = static_cast<double>(grid.cells.spacing);
  const double u_grav = std::sqrt(gravity_magnitude * h);
  const double u_char = std::max(std::sqrt(max_squared), u_grav);
  if (u_char == 0.0) return std::numeric_limits<float>::infinity();
  return static_cast<float>(static_cast<double>(cfl_target) * h / u_char);
}

float Simulation::cfl_number(float dt) const {
  double max_squared = 0.0;
#pragma omp simd reduction(max : max_squared)
  for (std::size_t i = 0; i < particles.size(); ++i) {
    const double x = particles.vx[i], y = particles.vy[i], z = particles.vz[i];
    max_squared = std::max(max_squared, x * x + y * y + z * z);
  }
  return static_cast<float>(std::sqrt(max_squared) * static_cast<double>(dt) /
                            static_cast<double>(grid.cells.spacing));
}

void Simulation::apply_gravity(float dt) {
  // The positive-side cell owns each interior face. Skip the wall faces and
  // apply the impulse when either adjacent cell is fluid or the face has
  // deposited marker support (so isolated markers near cell corners receive
  // the full gravitational acceleration on every face they sample).
  const auto &cells = grid.cells;
  const std::array<int, 3> cell_strides{1, cells.nx, cells.nx * cells.ny};
  const std::array<Field3D *, 3> faces{&grid.velocity.u, &grid.velocity.v,
                                       &grid.velocity.w};
  const std::array<const Field3D *, 3> weights{&grid.weight.u, &grid.weight.v,
                                               &grid.weight.w};
  for (int axis = 0; axis < 3; ++axis) {
    const float impulse = gravity[axis] * dt;
    if (impulse == 0.0f) continue;
    auto &velocity = *faces[axis];
    const auto &weight = *weights[axis];
    const int stride = cell_strides[axis];
#pragma omp parallel for if (particles.size() >= parallel_particle_threshold)
    for (int k = (axis == 2); k < cells.nz; ++k)
      for (int j = (axis == 1); j < cells.ny; ++j)
        for (int i = (axis == 0); i < cells.nx; ++i) {
          const auto cell = grid.pressure.index(i, j, k);
          if (grid.cell_types[cell] == CellType::fluid ||
              grid.cell_types[cell - stride] == CellType::fluid ||
              weight(i, j, k) > 0.0f)
            velocity(i, j, k) += impulse;
        }
  }
}

void Simulation::advect_particles(float dt) {
  const auto count = particles.size();
  const auto &velocity = grid.velocity;
#pragma omp parallel for if (count >= parallel_particle_threshold)
  for (std::size_t i = 0; i < count; ++i) {
    const float x = particles.x[i];
    const float y = particles.y[i];
    const float z = particles.z[i];
    const auto k1 = sample_velocity(velocity, x, y, z);
    const auto k2 =
        sample_velocity(velocity, x + 0.5f * dt * k1[0], y + 0.5f * dt * k1[1],
                        z + 0.5f * dt * k1[2]);
    const auto k3 =
        sample_velocity(velocity, x + 0.5f * dt * k2[0], y + 0.5f * dt * k2[1],
                        z + 0.5f * dt * k2[2]);
    const auto k4 = sample_velocity(velocity, x + dt * k3[0], y + dt * k3[1],
                                    z + dt * k3[2]);
    constexpr float sixth = 1.0f / 6.0f;
    particles.x[i] = x + dt * sixth * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]);
    particles.y[i] = y + dt * sixth * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]);
    particles.z[i] = z + dt * sixth * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2]);
  }
}

void Simulation::collide_with_box() {
  const auto &cells = grid.cells;
  collide_with_box(cells.origin,
                   {cells.origin[0] + float(cells.nx) * cells.spacing,
                    cells.origin[1] + float(cells.ny) * cells.spacing,
                    cells.origin[2] + float(cells.nz) * cells.spacing});
}

void Simulation::collide_with_box(std::array<float, 3> box_min,
                                  std::array<float, 3> box_max) {
  constexpr float wall_margin = 0.01f;
  constexpr float bounce = 0.35f;
  const float low_x = box_min[0] + wall_margin;
  const float high_x = box_max[0] - wall_margin;
  const float low_y = box_min[1] + wall_margin;
  const float high_y = box_max[1] - wall_margin;
  const float low_z = box_min[2] + wall_margin;
  const float high_z = box_max[2] - wall_margin;
  const auto count = particles.size();
  float *__restrict px = particles.x.data();
  float *__restrict py = particles.y.data();
  float *__restrict pz = particles.z.data();
  float *__restrict vx = particles.vx.data();
  float *__restrict vy = particles.vy.data();
  float *__restrict vz = particles.vz.data();
#pragma omp parallel for simd if (count >= parallel_particle_threshold)
  for (std::size_t i = 0; i < count; ++i) {
    const float x = px[i], y = py[i], z = pz[i];
    const float u = vx[i], v = vy[i], w = vz[i];
    px[i] = x < low_x ? low_x : (x > high_x ? high_x : x);
    vx[i] = x < low_x ? std::abs(u) * bounce
                      : (x > high_x ? -std::abs(u) * bounce : u);
    py[i] = y < low_y ? low_y : (y > high_y ? high_y : y);
    vy[i] = y < low_y ? std::abs(v) * bounce
                      : (y > high_y ? -std::abs(v) * bounce : v);
    pz[i] = z < low_z ? low_z : (z > high_z ? high_z : z);
    vz[i] = z < low_z ? std::abs(w) * bounce
                      : (z > high_z ? -std::abs(w) * bounce : w);
  }
}

}  // namespace flip
