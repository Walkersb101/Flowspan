#include <mpi.h>

#include <algorithm>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <memory>
#include <numbers>
#include <vector>

#include "flip/chimera_peer.hpp"
#include "mpi/exchange.hpp"

int main(int argc, char **argv) {
  sim::mpi::check_mpi(MPI_Init(&argc, &argv));
  int rank = 0, size = 0;
  sim::mpi::check_mpi(MPI_Comm_rank(MPI_COMM_WORLD, &rank));
  sim::mpi::check_mpi(MPI_Comm_size(MPI_COMM_WORLD, &size));
  if (size != 2 && size != 3) {
    if (rank == 0) std::cerr << "flip_mpi_chimera requires 2 or 3 MPI ranks\n";
    MPI_Finalize();
    return 1;
  }

  int windows = (size == 3) ? 100 : 40;
  float window_dt = 0.01f;
  if (argc > 1) windows = std::atoi(argv[1]);
  if (argc > 2) window_dt = std::strtof(argv[2], nullptr);

  constexpr float h = 0.05f;
  const float angle = std::numbers::pi_v<float> / 4.0f;
  const std::vector<flip::ChimeraDomainSpec> specs = [&] {
    if (size == 2) {
      return std::vector<flip::ChimeraDomainSpec>{
          {sim::Lattice3D(32, 8, 8, h), sim::RigidTransform3D::identity(), 2},
          {sim::Lattice3D(8, 24, 8, h),
           sim::RigidTransform3D::rotation_z(-angle, {1.25f, 0.29f, 0.0f}), 1},
      };
    }
    return std::vector<flip::ChimeraDomainSpec>{
        {sim::Lattice3D(24, 10, 8, h), sim::RigidTransform3D::identity(), 2},
        {sim::Lattice3D(8, 20, 8, h),
         sim::RigidTransform3D::rotation_z(-angle, {0.90f, 0.29f, 0.0f}), 1},
        {sim::Lattice3D(8, 20, 8, h),
         sim::RigidTransform3D::rotation_z(angle, {0.0f, 0.0f, 0.0f}), 1},
    };
  }();

  std::vector<std::unique_ptr<sim::mpi::MpiExchange>> owned_exchanges(size);
  std::vector<sim::sync::Exchange *> peer_exchanges(size, nullptr);
  for (int p = 0; p < size; ++p) {
    if (p == rank) continue;
    owned_exchanges[p] =
        std::make_unique<sim::mpi::MpiExchange>(MPI_COMM_WORLD, p);
    peer_exchanges[p] = owned_exchanges[p].get();
  }

  flip::ChimeraPeer peer(rank, specs, peer_exchanges);
  if (size == 2) {
    peer.seed_block_from_rank(1, {0.06f, 0.40f, 0.05f}, {0.28f, 0.65f, 0.30f},
                              {8, 16, 8});
  } else {
    peer.seed_block_from_rank(1, {0.06f, 0.35f, 0.05f}, {0.28f, 0.50f, 0.30f},
                              {6, 12, 6});
  }

  unsigned long initial_local = peer.simulation().particles.size();
  unsigned long initial_total = 0;
  MPI_Allreduce(&initial_local, &initial_total, 1, MPI_UNSIGNED_LONG, MPI_SUM,
                MPI_COMM_WORLD);

  if (rank == 0) {
    std::cout << "MPI Chimera " << size << "-rank run (" << initial_total
              << " total particles, " << windows << " windows)\n";
  }

  unsigned long total_received = 0;
  float max_speed_seen = 0.0f;
  int exit_code = 0;
  for (int w = 1; w <= windows; ++w) {
    const auto stats = peer.step_window(window_dt);
    total_received += stats.markers_received;
    const float local_speed = peer.simulation().diagnostics().max_speed;
    max_speed_seen = std::max(max_speed_seen, local_speed);

    const unsigned long local_count = peer.simulation().particles.size();
    std::vector<unsigned long> counts(size, 0);
    MPI_Allgather(&local_count, 1, MPI_UNSIGNED_LONG, counts.data(), 1,
                  MPI_UNSIGNED_LONG, MPI_COMM_WORLD);
    unsigned long current_total = 0;
    for (unsigned long c : counts) current_total += c;
    if (current_total != initial_total || !(local_speed < 6.0f)) exit_code = 1;

    if (rank == 0 && (w == 1 || w % 20 == 0 || w == windows)) {
      std::cout << "window " << std::setw(3) << w
                << " | iters=" << stats.iterations
                << (stats.converged ? " (conv)" : " (max) ")
                << " | dU=" << std::scientific << std::setprecision(2)
                << stats.max_fringe_velocity_change
                << " dP=" << stats.max_fringe_pressure_jump << " | particles=(";
      for (int p = 0; p < size; ++p)
        std::cout << (p ? ", " : "") << "r" << p << ":" << counts[p];
      std::cout << ")\n";
    }
  }

  std::vector<unsigned long> received_all(size, 0);
  MPI_Allgather(&total_received, 1, MPI_UNSIGNED_LONG, received_all.data(), 1,
                MPI_UNSIGNED_LONG, MPI_COMM_WORLD);
  // Every non-source domain must receive fluid in end-to-end traversal.
  if (received_all[0] == 0) exit_code = 1;
  if (size == 3 && received_all[2] == 0) exit_code = 1;

  int global_exit = 0;
  MPI_Allreduce(&exit_code, &global_exit, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  if (rank == 0) {
    std::cout << "Total received per rank: ";
    for (int p = 0; p < size; ++p)
      std::cout << (p ? ", " : "") << "r" << p << "=" << received_all[p];
    std::cout << (global_exit == 0 ? " | PASS\n" : " | FAIL\n");
  }

  sim::mpi::check_mpi(MPI_Finalize());
  return global_exit;
}
