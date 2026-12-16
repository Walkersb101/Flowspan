#pragma once

#include <array>
#include <cstddef>
#include <vector>

#include "flip/chimera.hpp"
#include "sync/exchange.hpp"

namespace flip {

struct ChimeraPeerWindowStats {
  int iterations = 0;
  bool converged = false;
  float max_fringe_velocity_change = 0.0f;
  float max_fringe_pressure_jump = 0.0f;
  float max_abs_divergence = 0.0f;
  std::size_t markers_sent = 0;
  std::size_t markers_received = 0;
};

// Rank-local static Chimera domain that couples with one peer over
// sim::sync::Exchange (in-process or MPI). Rank 0 owns the overlap region.
class ChimeraPeer {
 public:
  ChimeraPeer(int rank, ChimeraDomainSpec local_spec,
              ChimeraDomainSpec partner_spec, sim::sync::Exchange &exchange,
              ChimeraOptions options = {});

  // Adds a marker specified in world coordinates if owned by this rank.
  bool add_world_particle(std::array<float, 3> world_position,
                          std::array<float, 3> world_velocity = {0, 0, 0});

  // Seeds a rectangular block specified in `source_rank`'s local coordinates,
  // keeping only the markers owned by this rank.
  void seed_block_from_rank(int source_rank, std::array<float, 3> local_origin,
                            std::array<float, 3> local_size,
                            std::array<int, 3> samples,
                            std::array<float, 3> world_velocity = {0, 0, 0});

  ChimeraPeerWindowStats step_window(float window_dt);

  int rank() const { return rank_; }
  const Simulation &simulation() const { return sim_; }
  Simulation &simulation() { return sim_; }
  const ChimeraDomainSpec &spec() const { return local_spec_; }
  const std::vector<ChimeraFringeFace> &fringe_faces() const {
    return my_fringes_;
  }

 private:
  struct Snapshot {
    Particles particles;
    sim::StaggeredFaces velocity;
    sim::StaggeredFaces previous;
    Field3D pressure;
    std::vector<CellType> cell_types;
  };

  int rank_;
  ChimeraDomainSpec local_spec_;
  ChimeraDomainSpec partner_spec_;
  sim::sync::Exchange &exchange_;
  ChimeraOptions options_;
  Simulation sim_;
  std::vector<ChimeraFringeFace> my_fringes_;
  std::vector<ChimeraFringeFace> partner_fringes_;
  std::array<std::vector<std::size_t>, 3> solid_wall_indices_;

  void build_static_overlap();
  bool owns_world_point(std::array<float, 3> world_pos) const;
  Snapshot capture_snapshot() const;
  void restore_snapshot(const Snapshot &snapshot);
  std::vector<float> sample_partner_fringe_velocities() const;
  std::vector<float> sample_partner_fringe_pressures() const;
};

}  // namespace flip
