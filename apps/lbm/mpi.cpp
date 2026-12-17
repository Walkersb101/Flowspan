#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

#include "lbm/peer.hpp"
#include "lbm/solver.hpp"
#include "mpi/exchange.hpp"

namespace {

inline constexpr int tag_neg_x = 0;
inline constexpr int tag_pos_x = 1;

class MpiLbmHaloExchange final : public lbm::LbmHaloExchange {
 public:
  MpiLbmHaloExchange(MPI_Comm comm, int rank, int num_ranks)
      : comm_(comm),
        left_rank_((rank - 1 + num_ranks) % num_ranks),
        right_rank_((rank + 1) % num_ranks) {}

  void exchange(std::span<const double> send_left,
                std::span<const double> send_right,
                std::vector<double> &recv_left,
                std::vector<double> &recv_right) override {
    if (send_left.size() != send_right.size() ||
        send_left.size() >
            static_cast<std::size_t>(std::numeric_limits<int>::max())) {
      throw std::length_error("Invalid MPI LBM halo payload size");
    }
    const int count = static_cast<int>(send_left.size());
    recv_left.resize(send_right.size());
    recv_right.resize(send_left.size());

    // -x populations go to left_rank_ and arrive from right_rank_ (recv_right).
    sim::mpi::check_mpi(MPI_Sendrecv(send_left.data(), count, MPI_DOUBLE,
                                     left_rank_, tag_neg_x, recv_right.data(),
                                     count, MPI_DOUBLE, right_rank_, tag_neg_x,
                                     comm_, MPI_STATUS_IGNORE));

    // +x populations go to right_rank_ and arrive from left_rank_ (recv_left).
    sim::mpi::check_mpi(MPI_Sendrecv(send_right.data(), count, MPI_DOUBLE,
                                     right_rank_, tag_pos_x, recv_left.data(),
                                     count, MPI_DOUBLE, left_rank_, tag_pos_x,
                                     comm_, MPI_STATUS_IGNORE));
  }

 private:
  MPI_Comm comm_;
  int left_rank_;
  int right_rank_;
};

}  // namespace

int main(int argc, char **argv) {
  sim::mpi::check_mpi(MPI_Init(&argc, &argv));
  int rank = 0, size = 0;
  sim::mpi::check_mpi(MPI_Comm_rank(MPI_COMM_WORLD, &rank));
  sim::mpi::check_mpi(MPI_Comm_size(MPI_COMM_WORLD, &size));

  constexpr int nx_global = 16;
  constexpr int ny = 12;
  constexpr int nz = 4;
  constexpr double dx = 0.05;
  constexpr double dt = 0.005;
  constexpr double rho_ref = 1.225;
  constexpr double nu = 0.02;
  constexpr double gx = 0.05;
  constexpr int rest_steps = 20;
  constexpr double rest_speed_tol_ms = 1.0e-12;
  constexpr double exact_vel_tol_ms = 1.0e-12;
  constexpr double mach_limit = 0.3;
  constexpr double lattice_sound_speed = 0.57735026918962576;

  int steps = 100;
  if (argc > 1) steps = std::atoi(argv[1]);
  if (steps <= 0 || size > nx_global) {
    if (rank == 0) {
      std::cerr << "lbm_mpi_poiseuille requires positive steps and ranks <= "
                << nx_global << "\n";
    }
    MPI_Finalize();
    return 1;
  }

  const sim::Lattice3D lattice(nx_global, ny, nz, static_cast<float>(dx));
  const lbm::LbmUnits units{dx, dt, rho_ref, nu};
  const double speed_limit_ms =
      mach_limit * lattice_sound_speed * units.velocity_scale_ms();

  MpiLbmHaloExchange exchange(MPI_COMM_WORLD, rank, size);
  lbm::LbmPeer peer(rank, size, lattice, exchange, units);
  for (int k = 0; k < nz; ++k) {
    for (int i = 0; i < nx_global; ++i) {
      peer.set_solid(i, 0, k);
      peer.set_solid(i, ny - 1, k);
    }
  }

  int local_exit = 0;

  // 1. Hydrostatic rest check across periodic rank seams.
  for (int s = 0; s < rest_steps; ++s) peer.step();
  const double local_rest_speed = peer.diagnostics().max_speed_ms;
  double global_rest_speed = 0.0;
  sim::mpi::check_mpi(MPI_Allreduce(&local_rest_speed, &global_rest_speed, 1,
                                    MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD));
  if (!(global_rest_speed < rest_speed_tol_ms)) local_exit = 1;

  // 2. Poiseuille channel flow compared against single-rank LbmSolver.
  lbm::LbmSolver reference(lattice, units);
  for (int k = 0; k < nz; ++k) {
    for (int i = 0; i < nx_global; ++i) {
      reference.set_solid(i, 0, k);
      reference.set_solid(i, ny - 1, k);
    }
  }

  double local_max_speed = 0.0;
  for (int s = 0; s < steps; ++s) {
    peer.step({gx, 0.0, 0.0});
    reference.step({gx, 0.0, 0.0});
    const auto d = peer.diagnostics();
    if (!std::isfinite(d.kinetic_energy_lb) ||
        !(d.max_speed_ms < speed_limit_ms)) {
      local_exit = 1;
    }
    local_max_speed = std::max(local_max_speed, d.max_speed_ms);
  }

  double local_max_diff = 0.0;
  for (int k = 0; k < nz; ++k) {
    for (int j = 0; j < ny; ++j) {
      for (int li = 0; li < peer.nx_local(); ++li) {
        const int gi = peer.x_offset() + li;
        const auto u_peer = peer.velocity_ms(li, j, k);
        const auto u_ref = reference.velocity_ms(gi, j, k);
        for (int axis = 0; axis < 3; ++axis) {
          local_max_diff =
              std::max(local_max_diff, std::abs(u_peer[axis] - u_ref[axis]));
        }
      }
    }
  }

  double global_max_diff = 0.0;
  double global_max_speed = 0.0;
  sim::mpi::check_mpi(MPI_Allreduce(&local_max_diff, &global_max_diff, 1,
                                    MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD));
  sim::mpi::check_mpi(MPI_Allreduce(&local_max_speed, &global_max_speed, 1,
                                    MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD));

  if (!(global_max_diff < exact_vel_tol_ms) || !(global_max_speed > 0.01)) {
    local_exit = 1;
  }

  int global_exit = 0;
  sim::mpi::check_mpi(MPI_Allreduce(&local_exit, &global_exit, 1, MPI_INT,
                                    MPI_MAX, MPI_COMM_WORLD));

  if (rank == 0) {
    std::cout << "MPI LBM Poiseuille (" << size << " ranks, " << steps
              << " steps) | rest_max_u=" << std::scientific
              << std::setprecision(2) << global_rest_speed
              << " | max_u=" << global_max_speed
              << " | max_diff=" << global_max_diff
              << (global_exit == 0 ? " | PASS\n" : " | FAIL\n");
  }

  sim::mpi::check_mpi(MPI_Finalize());
  return global_exit;
}
