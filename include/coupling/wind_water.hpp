#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "flip/chimera.hpp"
#include "flip/simulation.hpp"
#include "lbm/nested.hpp"
#include "lbm/solver.hpp"
#include "sim/lattice.hpp"
#include "sim/source_sink.hpp"
#include "spray/spray.hpp"
#include "sync/time_coordinator.hpp"

namespace sim {
struct SceneConfig;
}

namespace coupling {

struct WindWaterOptions {
  // Number of LBM air substeps per FLIP water timestep.
  int lbm_substeps = 4;
  // Uniform body acceleration driving the air wind (m/s^2).
  std::array<double, 3> wind_accel_ms2{1.5, 0.0, 0.0};
  // Aerodynamic drag coupling coefficient (1/m) on free-surface water markers:
  //   a_drag = drag_coefficient * |u_air - u_p| * (u_air - u_p).
  float drag_coefficient = 0.25f;
  // Optional sloped funnel floor inside the main cube: y_floor(x) =
  // funnel_left_height * (1 - x / Lx), guiding fallen water into the outlet
  // pipe. Set to 0 to disable.
  float funnel_left_height_m = 0.0f;
  // Physical air properties for the LBM solver.
  double air_density_kg_m3 = 1.225;
  double air_kinematic_viscosity_m2_s = 0.0015;
  // Smagorinsky constant for subgrid air turbulence (0 = laminar).
  double air_smagorinsky_cs = 0.15;
  float water_flip_ratio = 0.95f;
  spray::SprayOptions spray;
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

// Chimera waterfall with an LBM crosswind over the first water domain and
// an outlet pipe in the last water domain.
class WindWaterfallSimulation {
 public:
  WindWaterfallSimulation(sim::Lattice3D main_cube,
                          flip::ChimeraDomainSpec outlet_pipe,
                          sim::ParticleSource source, sim::ParticleSink sink,
                          float flip_dt, WindWaterOptions options = {});
  WindWaterfallSimulation(std::vector<flip::ChimeraDomainSpec> water_domains,
                          sim::ParticleSource source, sim::ParticleSink sink,
                          float flip_dt, WindWaterOptions options = {});

  // Requires one air domain, one source in the first water domain's local
  // frame, and one sink in the outlet domain's local frame.
  static WindWaterfallSimulation from_scene_config(const sim::SceneConfig &cfg);

  double step(float target_dt = -1.0f);
  float frame_dt_s() const { return flip_dt_; }

  int outlet_domain_index() const {
    return static_cast<int>(chimera_.domain_count()) - 1;
  }

  const flip::ChimeraSimulation &chimera() const { return chimera_; }
  flip::ChimeraSimulation &chimera() { return chimera_; }
  const lbm::LbmSolver &air() const { return air_.level(0); }
  const lbm::LbmNestedGrid &nested_air() const { return air_; }
  lbm::LbmNestedGrid &nested_air() { return air_; }
  int add_air_refinement_region(std::array<float, 3> world_min,
                                std::array<float, 3> world_max,
                                int refinement_factor, int buffer_cells = 2) {
    return air_.add_refinement_region(world_min, world_max, refinement_factor,
                                      buffer_cells);
  }
  const spray::SprayParticles &spray() const { return spray_; }
  const sim::ParticleSource &source() const { return source_; }
  const sim::ParticleSink &sink() const { return sink_; }
  const WindWaterOptions &options() const { return options_; }
  WindWaterOptions &options() { return options_; }
  std::size_t total_emitted() const { return total_emitted_; }
  std::size_t total_drained() const { return total_drained_; }
  WindWaterDiagnostics diagnostics() const;
  sim::sync::StabilityStatus stability() const;
  const sim::sync::TimeCoordinator &time_coordinator() const {
    return time_coordinator_;
  }

 private:
  WindWaterfallSimulation(std::vector<flip::ChimeraDomainSpec> water_domains,
                          sim::Lattice3D air_lattice,
                          sim::ParticleSource source, sim::ParticleSink sink,
                          float flip_dt, WindWaterOptions options,
                          flip::ChimeraOptions chimera_options);

  sim::Lattice3D main_lattice_;
  float flip_dt_;
  WindWaterOptions options_;
  sim::ParticleSource source_;
  sim::ParticleSink sink_;
  flip::ChimeraSimulation chimera_;
  lbm::LbmNestedGrid air_;
  spray::SprayParticles spray_;
  std::size_t spray_step_ = 0;
  // Only these water-owned solids may be refilled when the water recedes.
  std::vector<std::vector<std::uint8_t>> water_solid_mask_;
  sim::sync::TimeCoordinator time_coordinator_;
  int lbm_node_id_ = -1;
  int flip_node_id_ = -1;
  double sim_time_s_ = 0.0;
  double emit_accumulator_s_ = 0.0;
  int last_flip_substeps_ = 1;
  int last_lbm_substeps_ = 1;
  double last_flip_step_dt_s_ = 0.0;
  bool last_substep_cap_hit_ = false;
  bool last_chimera_converged_ = true;
  int lbm_dt_halvings_ = 0;
  int lbm_calm_frames_ = 0;
  std::size_t total_emitted_ = 0;
  std::size_t total_drained_ = 0;

  void sync_cube_water_to_air();
  void apply_air_drag_to_cube(float dt);
  void update_spray(float dt);
};

}  // namespace coupling
