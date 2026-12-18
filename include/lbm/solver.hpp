#pragma once

#include <array>
#include <cstddef>
#include <vector>

#include "lbm/d3q19.hpp"
#include "sim/lattice.hpp"

namespace lbm {

enum class CellState : unsigned char { fluid = 0, solid = 1 };

// Physical-to-lattice unit conversion for a weakly compressible D3Q19 fluid.
struct LbmUnits {
  // Cell spacing (m), timestep (s), reference density (kg/m^3), and kinematic
  // viscosity (m^2/s). Defaults represent air at 20 C on a 0.05 m grid.
  double dx_m = 0.05;
  double dt_s = 1.0e-3;
  double density_kg_m3 = 1.225;
  double kinematic_viscosity_m2_s = 1.5e-5;
  // Smagorinsky constant C_s for subgrid-scale eddy viscosity. 0 disables LES
  // (pure laminar TRT). Typical values are 0.1 - 0.2.
  double smagorinsky_cs = 0.0;

  double velocity_scale_ms() const { return dx_m / dt_s; }
  double lattice_viscosity() const {
    return kinematic_viscosity_m2_s * dt_s / (dx_m * dx_m);
  }
  double tau_plus() const { return 0.5 + inv_cs_squared * lattice_viscosity(); }
  double tau_minus() const {
    return 0.5 + trt_magic_lambda / (tau_plus() - 0.5);
  }

  std::array<double, 3> to_lattice_velocity(std::array<double, 3> v_ms) const {
    const double inv = 1.0 / velocity_scale_ms();
    return {v_ms[0] * inv, v_ms[1] * inv, v_ms[2] * inv};
  }
  std::array<double, 3> to_world_velocity(std::array<double, 3> v_lb) const {
    const double s = velocity_scale_ms();
    return {v_lb[0] * s, v_lb[1] * s, v_lb[2] * s};
  }
  double to_gauge_pressure_pa(double rho_lb) const {
    const double s = velocity_scale_ms();
    return density_kg_m3 * s * s * cs_squared * (rho_lb - 1.0);
  }
  double to_lattice_density(double gauge_pressure_pa) const {
    const double s = velocity_scale_ms();
    return 1.0 + gauge_pressure_pa / (density_kg_m3 * s * s * cs_squared);
  }
  std::array<double, 3> to_lattice_accel(std::array<double, 3> a_ms2) const {
    const double scale = dt_s * dt_s / dx_m;
    return {a_ms2[0] * scale, a_ms2[1] * scale, a_ms2[2] * scale};
  }
};

struct LbmDiagnostics {
  double total_mass_lb = 0.0;
  double max_speed_lb = 0.0;
  double max_speed_ms = 0.0;
  double kinetic_energy_lb = 0.0;
  std::size_t fluid_cells = 0;
};

// Standalone 3D D3Q19 Two-Relaxation-Time (TRT) Lattice Boltzmann solver with
// Guo body forcing and halfway stationary/moving-wall bounce-back.
class LbmSolver {
 public:
  LbmSolver(sim::Lattice3D lattice, LbmUnits units = {});

  // Resets all fluid cells to equilibrium at (rho_lb, u_ms).
  void reset(double rho_lb = 1.0, std::array<double, 3> u_ms = {0.0, 0.0, 0.0});

  // Marks a cell as solid with an optional wall velocity in m/s (for moving
  // walls or coupled FLIP water obstacles).
  void set_solid(int i, int j, int k,
                 std::array<double, 3> wall_velocity_ms = {0.0, 0.0, 0.0});
  void set_fluid(int i, int j, int k);
  // Transitions a solid cell back to fluid and initializes its populations
  // from neighboring fluid cells (or fallback velocity) to avoid pressure
  // spikes when a moving boundary recedes.
  void refill_fluid_cell(int i, int j, int k,
                         std::array<double, 3> fallback_velocity_ms = {0, 0,
                                                                       0});

  // Advances one LBM timestep (collision + streaming + bounce-back) with an
  // optional uniform physical body acceleration (m/s^2).
  void step(std::array<double, 3> body_accel_ms2 = {0.0, 0.0, 0.0});

  // Optional per-cell body acceleration in m/s^2 (e.g. two-way interphase
  // momentum drag from falling water or spray), added to the global
  // body_accel_ms2 passed to step(). Unconditionally mass-conserving via Guo
  // forcing.
  void set_cell_accel(int i, int j, int k, std::array<double, 3> accel_ms2);
  void clear_cell_accels();

  // Dynamically rescales the lattice timestep to new_dt_s while preserving
  // physical density, physical velocity, and viscous stress tensor across all
  // fluid cells and moving-wall boundaries. Throws std::invalid_argument if
  // new_dt_s is non-positive, non-finite, or pushes tau_plus <= 0.505.
  void rescale_dt(double new_dt_s);

  const sim::Lattice3D &lattice() const { return lattice_; }
  const LbmUnits &units() const { return units_; }
  CellState cell_state(int i, int j, int k) const {
    return states_[lattice_.index(i, j, k)];
  }
  double density_lb(int i, int j, int k) const {
    return rho_[lattice_.index(i, j, k)];
  }
  double gauge_pressure_pa(int i, int j, int k) const {
    return units_.to_gauge_pressure_pa(rho_[lattice_.index(i, j, k)]);
  }
  std::array<double, 3> velocity_lb(int i, int j, int k) const {
    const auto idx = lattice_.index(i, j, k);
    return {ux_[idx], uy_[idx], uz_[idx]};
  }
  std::array<double, 3> velocity_ms(int i, int j, int k) const {
    return units_.to_world_velocity(velocity_lb(i, j, k));
  }
  std::array<double, d3q19_directions> populations(int i, int j, int k) const;
  void set_populations(int i, int j, int k,
                       const std::array<double, d3q19_directions> &f_loc,
                       double rho_lb, std::array<double, 3> u_lb);
  LbmDiagnostics diagnostics() const;

 private:
  sim::Lattice3D lattice_;
  LbmUnits units_;
  double omega_plus_ = 1.0;
  double omega_minus_ = 1.0;
  std::vector<CellState> states_;
  // Structure-of-arrays populations: f_[q * cell_count + cell_idx].
  std::vector<double> f_;
  std::vector<double> f_next_;
  std::vector<double> rho_;
  std::vector<double> ux_, uy_, uz_;
  // Moving-wall velocities in lattice units for solid cells.
  std::vector<double> wall_ux_, wall_uy_, wall_uz_;
  // Optional per-cell physical body acceleration (m/s^2) for two-way coupling.
  bool has_cell_accels_ = false;
  std::vector<double> cell_ax_, cell_ay_, cell_az_;
};

}  // namespace lbm
