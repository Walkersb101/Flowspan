#pragma once

#include <array>
#include <cstddef>
#include <vector>

#include "sim/particles.hpp"

namespace sph {

struct SphOptions {
  // Particle rest spacing (m) and smoothing support radius h = 2 * spacing.
  float particle_spacing_m = 0.025f;
  float rest_density_kg_m3 = 1000.0f;
  // Weakly-compressible artificial sound speed (m/s).
  float sound_speed_ms = 20.0f;
  // Monaghan artificial viscosity coefficient (dimensionless).
  float viscosity_alpha = 0.1f;
  // Akinci cohesion / surface tension strength (m^3 / (kg * s^2)).
  float cohesion_strength = 0.05f;
  std::array<float, 3> gravity_ms2{0.0f, -9.81f, 0.0f};
  // Bounding box for solid wall collisions (m).
  std::array<float, 3> box_min{0.0f, 0.0f, 0.0f};
  std::array<float, 3> box_max{1.0f, 1.0f, 1.0f};
  float wall_restitution = 0.2f;
};

struct SphDiagnostics {
  std::size_t particle_count = 0;
  double max_speed_ms = 0.0;
  double max_density_ratio = 0.0;
  double kinetic_energy_j = 0.0;
  double potential_energy_j = 0.0;
  std::size_t isolated_particles = 0;
};

// Weakly-compressible 3D SPH solver with uniform spatial hashing, Tait EOS
// pressure, Monaghan artificial viscosity, and Akinci surface-tension cohesion.
// Designed for coherent splashes, thin sheets, and droplets that sit between
// bulk FLIP/APIC water and sparse ballistic spray.
class SphSolver {
 public:
  explicit SphSolver(SphOptions options = {});

  sim::Particles particles;
  const SphOptions &options() const { return options_; }
  SphOptions &options() { return options_; }

  float smoothing_radius() const { return smoothing_radius_; }
  float particle_mass() const { return particle_mass_; }

  // Seeds a regular lattice block of SPH particles at rest_density.
  void seed_block(std::array<float, 3> origin, std::array<float, 3> size,
                  std::array<float, 3> velocity = {0.0f, 0.0f, 0.0f});

  // Advances one symplectic-Euler WCSPH timestep.
  void step(float dt);

  // CFL-safe timestep for TimeCoordinator integration:
  // dt = cfl_target * h / (c_s + u_max).
  float cfl_dt(float cfl_target = 0.4f) const;

  // Number of neighbors within smoothing_radius() (excluding self) from the
  // most recent step().
  const std::vector<int> &neighbor_counts() const { return neighbor_counts_; }

  // Extracts particles with neighbor count <= max_neighbors and speed >=
  // min_speed_ms (for demotion from SPH to ballistic spray), removing them from
  // this solver and returning them in a sim::Particles container.
  sim::Particles extract_isolated(int max_neighbors = 2,
                                  float min_speed_ms = 0.0f);

  SphDiagnostics diagnostics() const;

 private:
  SphOptions options_;
  float smoothing_radius_ = 0.05f;
  float particle_mass_ = 0.015625f;
  std::vector<float> density_;
  std::vector<float> pressure_;
  std::vector<int> neighbor_counts_;

  void validate_options() const;
};

}  // namespace sph
