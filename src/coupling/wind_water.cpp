#include "coupling/wind_water.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace coupling {
namespace {

inline constexpr float half_cell = 0.5f;
inline constexpr float surface_phi_band_cells = 1.5f;

lbm::LbmUnits make_air_units(const sim::Lattice3D &lattice, float flip_dt,
                             const WindWaterOptions &options) {
  if (options.lbm_substeps <= 0)
    throw std::invalid_argument("lbm_substeps must be positive");
  if (!std::isfinite(flip_dt) || flip_dt <= 0.0f)
    throw std::invalid_argument("flip_dt must be positive");
  return lbm::LbmUnits{
      double(lattice.spacing),
      double(flip_dt) / double(options.lbm_substeps),
      options.air_density_kg_m3,
      options.air_kinematic_viscosity_m2_s,
  };
}

}  // namespace

WindWaterSimulation::WindWaterSimulation(sim::Lattice3D lattice, float flip_dt,
                                         WindWaterOptions options)
    : lattice_(lattice),
      flip_dt_(flip_dt),
      options_(options),
      water_(lattice_),
      air_(lattice_, make_air_units(lattice_, flip_dt_, options_)) {
  water_.flip_ratio = options_.water_flip_ratio;
  // Set top, bottom, front, and back channel walls as solid in LBM (periodic
  // in x so wind flows continuously through the channel).
  const int nx = lattice_.nx, ny = lattice_.ny, nz = lattice_.nz;
  for (int k = 0; k < nz; ++k) {
    for (int j = 0; j < ny; ++j) {
      for (int i = 0; i < nx; ++i) {
        if (j == 0 || j == ny - 1 || k == 0 || k == nz - 1)
          air_.set_solid(i, j, k);
      }
    }
  }
}

void WindWaterSimulation::seed_water_block(std::array<float, 3> origin,
                                           std::array<float, 3> size,
                                           std::array<int, 3> samples,
                                           std::array<float, 3> velocity) {
  auto &p = water_.particles;
  for (int k = 0; k < samples[2]; ++k) {
    for (int j = 0; j < samples[1]; ++j) {
      for (int i = 0; i < samples[0]; ++i) {
        p.x.push_back(origin[0] +
                      (float(i) + half_cell) / float(samples[0]) * size[0]);
        p.y.push_back(origin[1] +
                      (float(j) + half_cell) / float(samples[1]) * size[1]);
        p.z.push_back(origin[2] +
                      (float(k) + half_cell) / float(samples[2]) * size[2]);
        p.vx.push_back(velocity[0]);
        p.vy.push_back(velocity[1]);
        p.vz.push_back(velocity[2]);
      }
    }
  }
  water_.transfer_particles_to_grid();
  sync_water_obstacles_to_air();
}

void WindWaterSimulation::sync_water_obstacles_to_air() {
  const int nx = lattice_.nx, ny = lattice_.ny, nz = lattice_.nz;
  const auto &grid = water_.grid;
  for (int k = 1; k < nz - 1; ++k) {
    for (int j = 1; j < ny - 1; ++j) {
      for (int i = 0; i < nx; ++i) {
        const auto idx = lattice_.index(i, j, k);
        const bool is_water = (grid.cell_types[idx] == flip::CellType::fluid);
        if (is_water) {
          const double vx = half_cell * (grid.velocity.u(i, j, k) +
                                         grid.velocity.u(i + 1, j, k));
          const double vy = half_cell * (grid.velocity.v(i, j, k) +
                                         grid.velocity.v(i, j + 1, k));
          const double vz = half_cell * (grid.velocity.w(i, j, k) +
                                         grid.velocity.w(i, j, k + 1));
          air_.set_solid(i, j, k, {vx, vy, vz});
        } else if (air_.cell_state(i, j, k) == lbm::CellState::solid) {
          air_.refill_fluid_cell(i, j, k);
        }
      }
    }
  }
}

void WindWaterSimulation::apply_air_drag_to_water() {
  if (options_.drag_coefficient <= 0.0f) return;
  const int nx = lattice_.nx, ny = lattice_.ny, nz = lattice_.nz;
  const float h = lattice_.spacing;
  const float phi_limit = -surface_phi_band_cells * h;
  auto &p = water_.particles;
  const auto &phi = water_.grid.phi;

  for (std::size_t idx = 0; idx < p.size(); ++idx) {
    const int ci = std::clamp(
        static_cast<int>((p.x[idx] - lattice_.origin[0]) / h), 0, nx - 1);
    const int cj = std::clamp(
        static_cast<int>((p.y[idx] - lattice_.origin[1]) / h), 0, ny - 1);
    const int ck = std::clamp(
        static_cast<int>((p.z[idx] - lattice_.origin[2]) / h), 0, nz - 1);
    // Only apply aerodynamic wind drag near the free surface.
    if (phi(ci, cj, ck) < phi_limit) continue;

    // Average neighboring active air cells around this surface marker.
    double ax = 0.0, ay = 0.0, az = 0.0;
    int air_neighbors = 0;
    for (int dk = -1; dk <= 1; ++dk) {
      const int nk = ck + dk;
      if (nk < 1 || nk >= nz - 1) continue;
      for (int dj = -1; dj <= 1; ++dj) {
        const int nj = cj + dj;
        if (nj < 1 || nj >= ny - 1) continue;
        for (int di = -1; di <= 1; ++di) {
          const int ni = (ci + di + nx) % nx;
          if (air_.cell_state(ni, nj, nk) != lbm::CellState::fluid) continue;
          const auto u_air = air_.velocity_ms(ni, nj, nk);
          ax += u_air[0];
          ay += u_air[1];
          az += u_air[2];
          ++air_neighbors;
        }
      }
    }
    if (air_neighbors == 0) continue;
    const float inv_n = 1.0f / float(air_neighbors);
    const float rel_x = float(ax) * inv_n - p.vx[idx];
    const float rel_y = float(ay) * inv_n - p.vy[idx];
    const float rel_z = float(az) * inv_n - p.vz[idx];
    const float rel_speed =
        std::sqrt(rel_x * rel_x + rel_y * rel_y + rel_z * rel_z);
    const float factor = options_.drag_coefficient * rel_speed * flip_dt_;
    p.vx[idx] += factor * rel_x;
    p.vy[idx] += factor * rel_y;
    p.vz[idx] += factor * rel_z;
  }
}

void WindWaterSimulation::step() {
  // 1. Update LBM moving water obstacle mask & refill newly exposed air cells.
  sync_water_obstacles_to_air();

  // 2. Subcycle LBM air solver over the FLIP timestep.
  for (int s = 0; s < options_.lbm_substeps; ++s)
    air_.step(options_.wind_accel_ms2);

  // 3. Apply aerodynamic wind drag from LBM air onto free-surface FLIP markers.
  apply_air_drag_to_water();

  // 4. Advance FLIP water one timestep.
  water_.step(flip_dt_);
}

WindWaterDiagnostics WindWaterSimulation::diagnostics() const {
  WindWaterDiagnostics out;
  const auto w_diag = water_.diagnostics();
  const auto a_diag = air_.diagnostics();
  out.max_water_speed_ms = w_diag.max_speed;
  out.max_water_divergence = w_diag.max_abs_divergence;
  out.max_air_speed_ms = a_diag.max_speed_ms;
  out.max_air_mach = a_diag.max_speed_lb * std::sqrt(3.0);
  out.water_particles = water_.particles.size();
  out.air_cells = a_diag.fluid_cells;
  if (!water_.particles.vx.empty()) {
    double sum_vx = 0.0;
    for (float vx : water_.particles.vx) sum_vx += vx;
    out.mean_water_vx_ms = sum_vx / double(water_.particles.vx.size());
  }
  return out;
}

}  // namespace coupling
