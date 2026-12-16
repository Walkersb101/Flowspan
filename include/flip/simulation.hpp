#pragma once

#include <array>
#include <vector>

#include "flip/piston_projection.hpp"
#include "sim/lattice.hpp"
#include "sim/particles.hpp"

namespace flip {

using sim::Field3D;
using sim::Particles;

enum class CellType { air, fluid };

struct MacGrid {
  // Unit cube, x-fastest indexing. Face velocities and cell-centered pressure.
  static constexpr int resolution = 32;
  static constexpr float spacing = 1.0f / resolution;
  const sim::Lattice3D cells;
  MacGrid() : MacGrid({resolution, resolution, resolution, spacing}) {}
  sim::StaggeredFaces velocity{cells};
  sim::StaggeredFaces previous{cells};
  sim::StaggeredFaces weight{cells};
  // Kinematic pressure after free-surface projection. The weighted
  // reference uses the mean wet-cell mass as the density scale.
  Field3D pressure{cells};
  Field3D divergence{cells};
  // Cell markers use the same x-fastest indexing as pressure.
  std::vector<CellType> cell_types =
      std::vector<CellType>(pressure.values.size(), CellType::air);
  void clear();
  void enforce_walls();
  void extrapolate();
  void prepare_extrapolation();
  // Reuse the preceding extrapolation stencils while cell_types is unchanged.
  void extrapolate_from_stencils();
  void project(float dt);
  // Uses the face weights from deposition on the current particle positions.
  void project_with_deposited_mass(float dt);
  // Pressure projection for a fully wetted chamber; positions in x are
  // reconstructed from the prescribed piston and outlet for this step.
  PistonProjectionResult project(double dt, const PistonBoundary &boundary,
                                 Field3D &pressure_pa) {
    return project_piston_chamber(dt, boundary, velocity, pressure_pa,
                                  divergence);
  }

 private:
  friend class Simulation;
  explicit MacGrid(sim::Lattice3D geometry) : cells(geometry) {}

  struct PressureStencil {
    int cell;
    int diagonal;
    std::array<int, 6> neighbors;
  };
  std::array<std::vector<PressureStencil>, 2> pressure_stencils;

  struct ExtrapolationStencil {
    int face;
    unsigned samples;
  };
  std::array<std::vector<ExtrapolationStencil>, 3> extrapolation_stencils;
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
  float flip_ratio = 0.95f;
  Simulation();
  void reset();
  void reset(const Scenario &scenario);
  const Scenario &scenario() const { return initial; }
  void step(float dt);
  // Energy-consistent transfer and projection for the independent reference.
  void step_reference(float dt);
  Diagnostics diagnostics() const;

  void transfer_particles_to_grid();
  void transfer_grid_to_particles(float flip_ratio);

 private:
  friend class LocalDomain;
  friend class MultirateSimulation;
  explicit Simulation(sim::Lattice3D geometry) : grid(geometry) {}
  Scenario initial;
  void step(float dt, bool use_deposited_mass);
  void transfer_particles_to_grid(bool prepare_extrapolation);
  void scatter_particles(const Particles &samples, bool prepare_extrapolation);
  std::vector<float> blended_faces;
  void apply_gravity(float dt);
  void advect_particles(float dt);
  void collide_with_box();
};

}  // namespace flip
