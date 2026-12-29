#pragma once

#include <array>
#include <vector>

#include "flip/piston_projection.hpp"
#include "sim/lattice.hpp"
#include "sim/particles.hpp"

namespace coupling {
class WindWaterSimulation;
}

namespace flip {

using sim::Field3D;
using sim::Particles;

enum class CellType { air, fluid };

enum class TransferMode { flip, apic };

inline constexpr std::array<float, 3> earth_gravity_ms2{0.0f, -9.81f, 0.0f};

struct MacGrid {
  // Unit cube, x-fastest indexing. Face velocities and cell-centered pressure.
  static constexpr int resolution = 32;
  static constexpr float spacing = 1.0f / resolution;
  const sim::Lattice3D cells;
  explicit MacGrid(int resolution = MacGrid::resolution);
  explicit MacGrid(sim::Lattice3D geometry) : cells(geometry) {}
  sim::StaggeredFaces velocity{cells};
  sim::StaggeredFaces previous{cells};
  sim::StaggeredFaces weight{cells};
  // Kinematic pressure after free-surface projection, using the mean wet-cell
  // deposited mass as the density scale.
  Field3D pressure{cells};
  Field3D divergence{cells};
  // Cell-centered signed distance field (negative in fluid, positive in air)
  // reconstructed from particle positions for Ghost-Fluid free-surface BCs.
  Field3D phi{cells};
  // Cell markers use the same x-fastest indexing as pressure.
  std::vector<CellType> cell_types =
      std::vector<CellType>(pressure.values.size(), CellType::air);
  void clear();
  void enforce_walls();
  // Free-surface pressure projection. FLIP uses deposited face weights; APIC
  // uses uniform liquid density so uneven marker support does not create
  // hydrostatic drift.
  void project(float dt, TransferMode transfer = TransferMode::flip);
  // Pressure projection for a fully wetted chamber; positions in x are
  // reconstructed from the prescribed piston and outlet for this step.
  PistonProjectionResult project(double dt, const PistonBoundary &boundary,
                                 Field3D &pressure_pa) {
    return project_piston_chamber(dt, boundary, velocity, pressure_pa,
                                  divergence);
  }
};

struct Diagnostics {
  float max_speed = 0;
  float max_abs_divergence = 0;
};

struct StepTimings {
  double gravity_ms = 0;
  double advection_ms = 0;
  double collisions_ms = 0;
  double particle_to_grid_ms = 0;
  double projection_ms = 0;
  double grid_to_particle_ms = 0;
};

struct Scenario {
  std::array<float, 3> origin{0.1f, 0.35f, 0.25f};
  std::array<float, 3> size{0.5f, 0.5f, 0.5f};
  std::array<float, 3> velocity{0.15f, 0, 0};
  static constexpr int max_samples = 80;
  std::array<int, 3> samples{32, 32, 32};
  int count() const { return samples[0] * samples[1] * samples[2]; }
};

class Simulation {
 public:
  Particles particles;
  MacGrid grid;
  StepTimings timings;
  TransferMode transfer_mode = TransferMode::flip;
  float flip_ratio = 0.95f;
  // Body acceleration in grid coordinates, in m/s².
  std::array<float, 3> gravity = earth_gravity_ms2;
  float vorticity_confinement = 0.0f;
  explicit Simulation(int resolution = MacGrid::resolution);
  explicit Simulation(sim::Lattice3D geometry) : grid(geometry) {}
  void reset();
  void reset(const Scenario &scenario);
  const Scenario &scenario() const { return initial; }
  void step(float dt);
  Diagnostics diagnostics() const;
  // CFL timestep using the larger of particle speed and sqrt(|g| * h).
  // Returns infinity when both speeds are zero.
  float cfl_dt(float cfl_target = 0.8f) const;
  float cfl_number(float dt) const;

  void transfer_particles_to_grid();
  void transfer_grid_to_particles(float flip_ratio);
  void advect_particles(float dt);

 private:
  friend class LocalDomain;
  friend class MultirateSimulation;
  friend class ChimeraSimulation;
  friend class ChimeraPeer;
  friend class coupling::WindWaterSimulation;
  Scenario initial;
  void scatter_particles(const Particles &samples);
  std::vector<float> blended_faces;
  void apply_gravity(float dt);
  void collide_with_box();
  void collide_with_box(std::array<float, 3> box_min,
                        std::array<float, 3> box_max);
};

}  // namespace flip
