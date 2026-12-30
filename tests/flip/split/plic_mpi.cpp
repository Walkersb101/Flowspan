#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <iostream>
#include <numeric>

#include "flip/chimera_peer.hpp"
#include "flip/plic.hpp"
#include "flip/split.hpp"
#include "mpi/exchange.hpp"

namespace {

bool aligned_split(int rank) {
  sim::mpi::MpiExchange exchange(MPI_COMM_WORLD, 1 - rank);
  constexpr int resolution = 8;
  flip::Simulation seed(resolution);
  seed.reset({{0.535f, 0.0f, 0.125f},
              {0.375f, 0.35f, 0.625f},
              {-0.8f, 0.0f, 0.0f},
              {8, 6, 10}});
  std::ranges::fill(seed.particles.c_ux, 0.25f);
  flip::LocalDomain domain(rank == 0, resolution);
  domain.set_transfer_mode(flip::TransferMode::apic);
  domain.reset(seed.particles);
  const bool affine_preserved =
      rank == 0 || domain.particles().c_ux.front() == 0.25f;
  if (rank == 1)
    domain.initialize_volume_fraction({0.535f, 0.0f, 0.125f},
                                      {0.91f, 0.35f, 0.75f});
  const double initial = domain.owned_volume();

  exchange.begin_step(0);
  domain.step(0.08f, exchange);
  exchange.finish_step();

  const std::array local{initial, domain.owned_volume()};
  std::array<double, 2> global{};
  sim::mpi::check_mpi(MPI_Allreduce(local.data(), global.data(), global.size(),
                                    MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD));
  const double drift = std::abs(global[1] - global[0]) / global[0];
  if (rank == 0)
    std::cout << "MPI split volume relative drift " << drift
              << ", dry-side gain (cell volumes) " << local[1] << '\n';
  return affine_preserved && drift < 1e-5 && domain.max_divergence() < 1e-3 &&
         (rank == 1 || domain.owned_volume() > 0.0);
}

bool abutting_chimera(int rank) {
  sim::mpi::MpiExchange exchange(MPI_COMM_WORLD, 1 - rank);
  const auto identity = sim::RigidTransform3D::identity();
  const std::array specs{
      flip::ChimeraDomainSpec{sim::Lattice3D(4, 8, 8, 0.125f), identity, 1},
      flip::ChimeraDomainSpec{
          sim::Lattice3D(4, 8, 8, 0.125f, {0.5f, 0.0f, 0.0f}), identity, 2}};
  flip::ChimeraOptions options;
  options.transfer_mode = flip::TransferMode::apic;
  options.world_gravity = {};
  flip::ChimeraPeer peer(rank, specs[rank], specs[1 - rank], exchange, options);
  peer.seed_block_from_rank(0, {0.25f, 0.25f, 0.25f}, {0.25f, 0.5f, 0.5f},
                            {8, 12, 12}, {1.0f, 0.0f, 0.0f});
  if (rank == 0)
    flip::initialize_volume_fraction(peer.simulation().grid.volume_fraction,
                                     {0.25f, 0.25f, 0.25f},
                                     {0.5f, 0.75f, 0.75f});
  const auto &f = peer.simulation().grid.volume_fraction.values;
  const double initial = std::accumulate(f.begin(), f.end(), 0.0);
  exchange.begin_step(0);
  const auto first = peer.step_window(0.025f);
  exchange.finish_step();
  const auto after_handoff = f;
  const double first_volume = std::accumulate(f.begin(), f.end(), 0.0);
  exchange.begin_step(1);
  peer.step_window(0.025f);
  exchange.finish_step();
  const double second_volume = std::accumulate(f.begin(), f.end(), 0.0);
  if (rank == 0) return first.markers_sent > 0;
  std::cout << "MPI Chimera received " << first.markers_received
            << " markers and " << first_volume << " cell volumes\n";
  return initial == 0.0 && first.markers_received > 0 && first_volume > 0.0 &&
         f != after_handoff && second_volume > 0.0;
}

}  // namespace

int main(int argc, char **argv) {
  using sim::mpi::check_mpi;
  check_mpi(MPI_Init(&argc, &argv));
  int rank = 0;
  check_mpi(MPI_Comm_rank(MPI_COMM_WORLD, &rank));
  try {
    const bool split_passed = aligned_split(rank);
    const bool chimera_passed = abutting_chimera(rank);
    if (!split_passed || !chimera_passed)
      std::cerr << "Rank " << rank << " PLIC verification failed (split "
                << split_passed << ", Chimera " << chimera_passed << ")\n";
    check_mpi(MPI_Finalize());
    return split_passed && chimera_passed ? 0 : 1;
  } catch (const std::exception &error) {
    std::cerr << "Rank " << rank << ": " << error.what() << '\n';
    MPI_Abort(MPI_COMM_WORLD, 1);
    return 1;
  }
}
