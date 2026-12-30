#pragma once

#include <array>
#include <cstddef>
#include <functional>
#include <memory>
#include <vector>

#include "flip/simulation.hpp"
#include "sim/lattice.hpp"
#include "sim/transform.hpp"

namespace flip {

struct ChimeraDomainSpec {
  sim::Lattice3D lattice;
  sim::RigidTransform3D transform = sim::RigidTransform3D::identity();
  int substeps_per_window = 1;
};

struct ChimeraOptions {
  std::array<float, 3> world_gravity = earth_gravity_ms2;
  TransferMode transfer_mode = TransferMode::flip;
  float flip_ratio = 0.95f;
  int max_iterations = 4;
  float relaxation = 0.5f;
  float velocity_tolerance = 1e-3f;
  float pressure_tolerance = 5e-3f;
};

struct ChimeraFringeFace {
  int axis = 0;  // 0 = u, 1 = v, 2 = w
  int i = 0;
  int j = 0;
  int k = 0;
  int donor_domain = -1;
  std::array<float, 3> world_position{0, 0, 0};
  std::array<float, 3> partner_local_position{0, 0, 0};
  float pressure_distance_m = 0.0f;
};

struct ChimeraWindowStats {
  int iterations = 0;
  bool converged = false;
  float max_fringe_velocity_change = 0.0f;
  float max_fringe_pressure_jump = 0.0f;
  std::vector<float> max_abs_divergence;
  std::vector<std::size_t> markers_received;
};

// Static overset (Chimera) coupled FLIP simulation with an arbitrary number of
// overlapping domains, each with its own static rigid transform and integer
// substep count per coupling window. Finer domains own overlap regions,
// with ties resolved by lower domain index.
class ChimeraSimulation {
 public:
  explicit ChimeraSimulation(std::vector<ChimeraDomainSpec> specs,
                             ChimeraOptions options = {});
  ChimeraSimulation(ChimeraDomainSpec primary, ChimeraDomainSpec secondary,
                    ChimeraOptions options = {});

  // Adds a marker specified in world coordinates to the highest-priority
  // containing domain. Returns the owning domain index, or -1 if outside all.
  int add_world_particle(std::array<float, 3> world_position,
                         std::array<float, 3> world_velocity = {0, 0, 0});

  // Seeds a rectangular block of markers in domain `domain_index`'s local
  // coordinates. Markers that fall in a higher-priority domain's overlap are
  // routed to the owning domain automatically.
  void seed_local_block(int domain_index, std::array<float, 3> local_origin,
                        std::array<float, 3> local_size,
                        std::array<int, 3> samples,
                        std::array<float, 3> world_velocity = {0, 0, 0});

  // Initialize PLIC volume fraction across all domains using 2x2x2 sub-cell
  // quadrature of a world-space liquid indicator (supports rotated & nested
  // Chimera geometries).
  void initialize_volume_fraction(
      const std::function<bool(std::array<float, 3>)> &inside_world);

  // Total liquid volume (m^3) weighted by 2x2x2 sub-cell ownership.
  // The quadrature resolves aligned 2:1 patch boundaries exactly.
  double total_volume_m3() const;

  ChimeraWindowStats step_window(float window_dt);

  std::size_t domain_count() const { return domains_.size(); }
  const Simulation &domain(int index) const { return *domains_[index]; }
  Simulation &domain(int index) { return *domains_[index]; }
  const ChimeraDomainSpec &spec(int index) const { return specs_[index]; }
  const std::vector<ChimeraFringeFace> &fringe_faces(int index) const {
    return fringe_faces_[index];
  }
  std::size_t total_particles() const {
    std::size_t total = 0;
    for (const auto &d : domains_) total += d->particles.size();
    return total;
  }

  // Samples a domain's staggered velocity field at a world-space point and
  // returns the velocity vector in world coordinates.
  std::array<float, 3> sample_world_velocity(
      int domain_index, std::array<float, 3> world_position) const;
  // Samples a domain's cell-centered kinematic pressure (m^2/s^2) at a
  // world-space point.
  float sample_world_pressure(int domain_index,
                              std::array<float, 3> world_position) const;

 private:
  struct DomainSnapshot {
    Particles particles;
    sim::StaggeredFaces velocity;
    sim::StaggeredFaces previous;
    Field3D pressure;
    Field3D volume_fraction;
    std::vector<CellType> cell_types;
  };

  std::vector<ChimeraDomainSpec> specs_;
  ChimeraOptions options_;
  std::vector<std::unique_ptr<Simulation>> domains_;
  std::vector<std::vector<ChimeraFringeFace>> fringe_faces_;
  std::vector<std::array<std::vector<std::size_t>, 3>> solid_wall_indices_;

  void build_static_overlap();
  DomainSnapshot capture_snapshot(int domain_index) const;
  void restore_snapshot(int domain_index, const DomainSnapshot &snapshot);
  std::vector<std::size_t> handoff_markers(
      const std::vector<Particles> &exited_to_partner);
};

// Builds a static hierarchy of 2:1 nested Chimera domains from `base_lattice`
// (level 0, spacing h, 1 substep) down to the refined region
// [world_min, world_max] at spacing h / refinement_factor. `refinement_factor`
// must be a power of two >= 2; intermediate 2:1 levels are padded by
// `buffer_cells` parent cells and snapped to parent cell boundaries.
std::vector<ChimeraDomainSpec> make_nested_chimera_specs(
    sim::Lattice3D base_lattice, std::array<float, 3> world_min,
    std::array<float, 3> world_max, int refinement_factor,
    int buffer_cells = 2);

}  // namespace flip
