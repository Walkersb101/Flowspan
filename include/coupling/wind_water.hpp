#pragma once

#include <array>
#include <cstddef>

#include "flip/simulation.hpp"
#include "lbm/solver.hpp"
#include "sim/lattice.hpp"

namespace coupling {

struct WindWaterOptions {
  // Number of LBM air substeps per FLIP water timestep.
  int lbm_substeps = 4;
  // Uniform body acceleration driving the air wind (m/s^2).
  std::array<double, 3> wind_accel_ms2{1.5, 0.0, 0.0};
  // Aerodynamic drag coupling coefficient (1/m) on free-surface water markers:
  //   a_drag = drag_coefficient * |u_air - u_p| * (u_air - u_p).
  float drag_coefficient = 0.25f;
  // Physical air properties for the LBM solver.
  double air_density_kg_m3 = 1.225;
  double air_kinematic_viscosity_m2_s = 0.015;
  float water_flip_ratio = 0.95f;
};

struct WindWaterDiagnostics {
  float max_water_speed_ms = 0.0f;
  float max_water_divergence = 0.0f;
  double max_air_speed_ms = 0.0;
  double max_air_mach = 0.0;
  double mean_water_vx_ms = 0.0;
  std::size_t water_particles = 0;
  std::size_t air_cells = 0;
};

// Two-way coupled single-phase air (D3Q19 TRT LBM) and single-phase water
// (FLIP) sharing a moving free surface on a common Cartesian lattice.
class WindWaterSimulation {
 public:
  WindWaterSimulation(sim::Lattice3D lattice, float flip_dt,
                      WindWaterOptions options = {});

  // Seeds a rectangular block of water particles in world/lattice coordinates.
  void seed_water_block(std::array<float, 3> origin, std::array<float, 3> size,
                        std::array<int, 3> samples,
                        std::array<float, 3> velocity = {0.0f, 0.0f, 0.0f});

  // Advances one FLIP water step and `options.lbm_substeps` LBM air substeps
  // with two-way free-surface coupling.
  void step();

  const flip::Simulation &water() const { return water_; }
  flip::Simulation &water() { return water_; }
  const lbm::LbmSolver &air() const { return air_; }
  lbm::LbmSolver &air() { return air_; }
  const WindWaterOptions &options() const { return options_; }
  WindWaterOptions &options() { return options_; }
  float flip_dt() const { return flip_dt_; }
  WindWaterDiagnostics diagnostics() const;

 private:
  sim::Lattice3D lattice_;
  float flip_dt_;
  WindWaterOptions options_;
  flip::Simulation water_;
  lbm::LbmSolver air_;

  void sync_water_obstacles_to_air();
  void apply_air_drag_to_water();
};

}  // namespace coupling
