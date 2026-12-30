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

// Rank-local static Chimera domain that couples with an arbitrary number of
// peers over sim::sync::Exchange (in-process or MPI). Lower ranks have
// ownership priority in overlap regions.
class ChimeraPeer {
 public:
  // General N-rank constructor. `peer_exchanges` has size `all_specs.size()`
  // with `peer_exchanges[rank] == nullptr` and non-null exchanges for every
  // peer rank `p != rank`.
  ChimeraPeer(int rank, std::vector<ChimeraDomainSpec> all_specs,
              std::vector<sim::sync::Exchange *> peer_exchanges,
              ChimeraOptions options = {});

  // Convenience 2-rank constructor.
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
  int domain_count() const { return static_cast<int>(all_specs_.size()); }
  const Simulation &simulation() const { return sim_; }
  Simulation &simulation() { return sim_; }
  const ChimeraDomainSpec &spec() const { return all_specs_[rank_]; }
  const std::vector<ChimeraFringeFace> &fringe_faces() const {
    return my_fringes_;
  }

 private:
  struct Snapshot {
    Particles particles;
    sim::StaggeredFaces velocity;
    sim::StaggeredFaces previous;
    Field3D pressure;
    Field3D volume_fraction;
    std::vector<CellType> cell_types;
  };

  struct PeerLink {
    int peer_rank = -1;
    sim::sync::Exchange *exchange = nullptr;
    // Indices into `my_fringes_` whose donor is `peer_rank`.
    std::vector<std::size_t> recv_fringe_indices;
    // Fringe faces of `peer_rank` whose donor is `rank_`.
    std::vector<ChimeraFringeFace> send_fringes;
  };

  int rank_;
  std::vector<ChimeraDomainSpec> all_specs_;
  std::vector<sim::sync::Exchange *> peer_exchanges_;
  ChimeraOptions options_;
  Simulation sim_;
  std::vector<ChimeraFringeFace> my_fringes_;
  std::array<std::vector<std::size_t>, 3> solid_wall_indices_;
  std::vector<PeerLink> links_;

  void build_static_overlap();
  int owner_of_world_point(std::array<float, 3> world_pos) const;
  Snapshot capture_snapshot() const;
  void restore_snapshot(const Snapshot &snapshot);
  std::vector<float> sample_send_velocities(const PeerLink &link) const;
  std::vector<float> sample_send_pressures(const PeerLink &link) const;
};

}  // namespace flip
