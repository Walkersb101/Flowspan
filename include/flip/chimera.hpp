#pragma once

#include <array>
#include <cstddef>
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
  std::array<float, 3> world_gravity{0.0f, -9.81f, 0.0f};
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
  std::array<float, 3> world_position{0, 0, 0};
  std::array<float, 3> partner_local_position{0, 0, 0};
};

struct ChimeraWindowStats {
  int iterations = 0;
  bool converged = false;
  float max_fringe_velocity_change = 0.0f;
  float max_fringe_pressure_jump = 0.0f;
  std::array<float, 2> max_abs_divergence{0.0f, 0.0f};
  std::array<std::size_t, 2> markers_transferred{0, 0};  // 0->1, 1->0
};

// Static overset (Chimera) coupled FLIP simulation with two overlapping
// domains, each with its own static rigid transform and integer substep count
// per coupling window. Domain 0 has ownership priority in the overlap region.
class ChimeraSimulation {
 public:
  ChimeraSimulation(ChimeraDomainSpec primary, ChimeraDomainSpec secondary,
                    ChimeraOptions options = {});

  // Adds a marker specified in world coordinates to the owning domain.
  // Returns the owning domain index (0 or 1), or -1 if outside both domains.
  int add_world_particle(std::array<float, 3> world_position,
                         std::array<float, 3> world_velocity = {0, 0, 0});

  // Seeds a rectangular block of markers in domain `domain_index`'s local
  // coordinates. Markers that fall in the other domain's priority region are
  // routed to the owning domain automatically.
  void seed_local_block(int domain_index, std::array<float, 3> local_origin,
                        std::array<float, 3> local_size,
                        std::array<int, 3> samples,
                        std::array<float, 3> world_velocity = {0, 0, 0});

  ChimeraWindowStats step_window(float window_dt);

  const Simulation &domain(int index) const { return domains_[index]; }
  Simulation &domain(int index) { return domains_[index]; }
  const ChimeraDomainSpec &spec(int index) const { return specs_[index]; }
  const std::vector<ChimeraFringeFace> &fringe_faces(int index) const {
    return fringe_faces_[index];
  }
  std::size_t total_particles() const {
    return domains_[0].particles.size() + domains_[1].particles.size();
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
    std::vector<CellType> cell_types;
  };

  std::array<ChimeraDomainSpec, 2> specs_;
  ChimeraOptions options_;
  std::array<Simulation, 2> domains_;
  std::array<std::vector<ChimeraFringeFace>, 2> fringe_faces_;
  std::array<std::array<std::vector<std::size_t>, 3>, 2> solid_wall_indices_;

  void build_static_overlap();
  DomainSnapshot capture_snapshot(int domain_index) const;
  void restore_snapshot(int domain_index, const DomainSnapshot &snapshot);
  std::array<std::size_t, 2> handoff_markers(
      const std::array<Particles, 2> &exited_to_partner);
};

}  // namespace flip
