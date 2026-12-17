#pragma once

#include <array>
#include <cassert>
#include <cstddef>
#include <span>
#include <vector>

#include "lbm/d3q19.hpp"
#include "lbm/solver.hpp"
#include "sim/lattice.hpp"

namespace lbm {

// Number of D3Q19 populations crossing a constant-x plane in each direction.
inline constexpr std::size_t d3q19_x_halo_directions = 5;
inline constexpr std::array<std::size_t, d3q19_x_halo_directions>
    d3q19_pos_x_dirs{1, 7, 9, 11, 13};
inline constexpr std::array<std::size_t, d3q19_x_halo_directions>
    d3q19_neg_x_dirs{2, 8, 10, 12, 14};

// Transport abstraction for periodic 1D x-slab halo exchange between adjacent
// ranks. Left neighbor is (rank - 1 + num_ranks) % num_ranks and right neighbor
// is (rank + 1) % num_ranks.
//
// Each call transfers:
//   - send_left  -> left neighbor's recv_right (populations moving in -x)
//   - send_right -> right neighbor's recv_left (populations moving in +x)
// Both outgoing and incoming buffers contain d3q19_x_halo_directions * ny * nz
// doubles.
struct LbmHaloExchange {
  virtual ~LbmHaloExchange() = default;
  virtual void exchange(std::span<const double> send_left,
                        std::span<const double> send_right,
                        std::vector<double> &recv_left,
                        std::vector<double> &recv_right) = 0;
};

// M-rank distributed D3Q19 TRT+LES Lattice Boltzmann solver decomposed into
// slabs along the x-axis with 1-cell ghost layers at padded_i = 0 (-x) and
// padded_i = nx_local + 1 (+x) and periodic wrap between rank 0 and
// rank num_ranks - 1.
class LbmPeer {
 public:
  LbmPeer(int rank, int num_ranks, sim::Lattice3D global_lattice,
          LbmHaloExchange &exchange, LbmUnits units = {});

  // Resets all cells (interior + ghost) to equilibrium at (rho_lb, u_ms).
  void reset(double rho_lb = 1.0, std::array<double, 3> u_ms = {0.0, 0.0, 0.0});

  // Marks a global cell as solid with an optional wall velocity in m/s.
  // Updates interior and/or periodic ghost planes if global_i falls on them so
  // halfway bounce-back across rank seams matches single-rank LbmSolver.
  void set_solid(int global_i, int j, int k,
                 std::array<double, 3> wall_velocity_ms = {0.0, 0.0, 0.0});

  // Marks a global cell as fluid on interior and/or periodic ghost planes.
  void set_fluid(int global_i, int j, int k);

  // Transitions a solid global cell back to fluid and initializes its
  // populations from neighboring interior fluid cells (or fallback velocity)
  // when owned by this rank, and updates periodic ghost planes if matched.
  void refill_fluid_cell(int global_i, int j, int k,
                         std::array<double, 3> fallback_velocity_ms = {0, 0,
                                                                       0});

  // Advances one LBM timestep:
  //   1. Collide & stream on interior cells padded_i in [1, nx_local].
  //   2. Pack & exchange 5 outgoing populations on each x-halo plane.
  //   3. Unpack received populations into padded_i = 1 (+x) and nx_local (-x).
  //   4. Swap populations and refresh interior macroscopic fields.
  void step(std::array<double, 3> body_accel_ms2 = {0.0, 0.0, 0.0});

  int rank() const { return rank_; }
  int num_ranks() const { return num_ranks_; }
  int x_offset() const { return x_offset_; }
  int nx_local() const { return nx_local_; }
  const sim::Lattice3D &global_lattice() const { return global_lattice_; }
  const LbmUnits &units() const { return units_; }

  bool owns_global_x(int global_i) const {
    return global_i >= x_offset_ && global_i < x_offset_ + nx_local_;
  }

  // Local interior queries take local_i in [0, nx_local), j in [0, ny),
  // k in [0, nz).
  CellState cell_state(int local_i, int j, int k) const;
  // Padded cell state query for padded_i in [0, nx_local + 2), including
  // left ghost (0) and right ghost (nx_local + 1).
  CellState padded_cell_state(int padded_i, int j, int k) const;
  double density_lb(int local_i, int j, int k) const;
  double gauge_pressure_pa(int local_i, int j, int k) const;
  std::array<double, 3> velocity_lb(int local_i, int j, int k) const;
  std::array<double, 3> velocity_ms(int local_i, int j, int k) const;

  // Global-coordinate convenience queries (requires owns_global_x(global_i)).
  double density_lb_global(int global_i, int j, int k) const;
  std::array<double, 3> velocity_ms_global(int global_i, int j, int k) const;

  // Local diagnostics over interior fluid cells.
  LbmDiagnostics diagnostics() const;

 private:
  std::size_t padded_size() const {
    return std::size_t(padded_nx_) * global_lattice_.ny * global_lattice_.nz;
  }
  std::size_t index(int padded_i, int j, int k) const {
    assert(padded_i >= 0 && padded_i < padded_nx_ && j >= 0 &&
           j < global_lattice_.ny && k >= 0 && k < global_lattice_.nz);
    return (std::size_t(k) * global_lattice_.ny + j) * padded_nx_ + padded_i;
  }
  std::size_t halo_value_count() const {
    return d3q19_x_halo_directions * std::size_t(global_lattice_.ny) *
           std::size_t(global_lattice_.nz);
  }
  void set_solid_at(int padded_i, int j, int k,
                    const std::array<double, 3> &u_lb);
  void set_fluid_at(int padded_i, int j, int k);

  int rank_ = 0;
  int num_ranks_ = 1;
  int x_offset_ = 0;
  int nx_local_ = 0;
  int padded_nx_ = 0;
  sim::Lattice3D global_lattice_;
  LbmHaloExchange &exchange_;
  LbmUnits units_;
  double omega_plus_ = 1.0;
  double omega_minus_ = 1.0;

  std::vector<CellState> states_;
  // Structure-of-arrays populations: f_[q * padded_size + cell_idx].
  std::vector<double> f_;
  std::vector<double> f_next_;
  std::vector<double> rho_;
  std::vector<double> ux_, uy_, uz_;
  std::vector<double> wall_ux_, wall_uy_, wall_uz_;

  std::vector<double> send_left_;
  std::vector<double> send_right_;
  std::vector<double> recv_left_;
  std::vector<double> recv_right_;
};

}  // namespace lbm
