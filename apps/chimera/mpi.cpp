#include <mpi.h>

#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <numbers>

#include "flip/chimera_peer.hpp"
#include "mpi/exchange.hpp"

int main(int argc, char **argv) {
  sim::mpi::check_mpi(MPI_Init(&argc, &argv));
  int rank = 0, size = 0;
  sim::mpi::check_mpi(MPI_Comm_rank(MPI_COMM_WORLD, &rank));
  sim::mpi::check_mpi(MPI_Comm_size(MPI_COMM_WORLD, &size));
  if (size != 2) {
    if (rank == 0)
      std::cerr << "flip_mpi_chimera requires exactly 2 MPI ranks\n";
    MPI_Finalize();
    return 1;
  }

  int windows = 40;
  float window_dt = 0.01f;
  if (argc > 1) windows = std::atoi(argv[1]);
  if (argc > 2) window_dt = std::strtof(argv[2], nullptr);

  constexpr float h = 0.05f;
  const flip::ChimeraDomainSpec bottom{
      sim::Lattice3D(32, 8, 8, h),
      sim::RigidTransform3D::identity(),
      2,
  };
  const float angle = -std::numbers::pi_v<float> / 4.0f;
  const flip::ChimeraDomainSpec top{
      sim::Lattice3D(8, 24, 8, h),
      sim::RigidTransform3D::rotation_z(angle, {1.25f, 0.29f, 0.0f}),
      1,
  };

  sim::mpi::MpiExchange exchange(MPI_COMM_WORLD, 1 - rank);
  flip::ChimeraPeer peer(rank, rank == 0 ? bottom : top,
                         rank == 0 ? top : bottom, exchange);
  peer.seed_block_from_rank(1, {0.06f, 0.40f, 0.05f}, {0.28f, 0.65f, 0.30f},
                            {8, 16, 8});

  if (rank == 0) {
    std::cout << "MPI Chimera 2:1 multirate (rank 0: 32x8x8 @ 2x, rank 1: "
                 "8x24x8 tilted -45 deg @ 1x)\n";
  }

  std::size_t total_received = 0;
  for (int w = 1; w <= windows; ++w) {
    const auto stats = peer.step_window(window_dt);
    total_received += stats.markers_received;
    const unsigned long local_count = peer.simulation().particles.size();
    unsigned long peer_count = 0;
    MPI_Sendrecv(&local_count, 1, MPI_UNSIGNED_LONG, 1 - rank, 0, &peer_count,
                 1, MPI_UNSIGNED_LONG, 1 - rank, 0, MPI_COMM_WORLD,
                 MPI_STATUS_IGNORE);
    if (rank == 0 && (w == 1 || w % 10 == 0 || w == windows)) {
      std::cout << "window " << std::setw(3) << w
                << " | iters=" << stats.iterations
                << (stats.converged ? " (conv)" : " (max) ")
                << " | dU=" << std::scientific << std::setprecision(2)
                << stats.max_fringe_velocity_change
                << " dP=" << stats.max_fringe_pressure_jump
                << " | div0=" << stats.max_abs_divergence
                << " | particles=(r0:" << local_count << ", r1:" << peer_count
                << ") | r0_recv=" << total_received << "\n";
    }
  }

  sim::mpi::check_mpi(MPI_Finalize());
  return 0;
}
