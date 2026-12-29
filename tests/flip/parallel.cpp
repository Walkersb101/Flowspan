#include "flip/parallel.hpp"

#include <omp.h>

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <ranges>
#include <vector>

#include "flip/simulation.hpp"

TEST_CASE(
    "Parallel ranges visit every element once with uneven and empty chunks",
    "[threading]") {
  omp_set_dynamic(0);
  for (int workers : {1, 4}) {
    omp_set_num_threads(workers);
    for (std::size_t count : {0, 1, 43}) {
      std::vector<int> visits(count);
      flip::parallel_for_each(visits, [](int &visits) { ++visits; });
      REQUIRE(
          std::ranges::all_of(visits, [](int visits) { return visits == 1; }));
    }
  }
}

TEST_CASE("FLIP and APIC simulations match across 1, 2, and 4 OpenMP threads",
          "[flip][parallel]") {
  constexpr float dt = 1.0f / 120;
  constexpr int steps = 2;
  constexpr int grid_res = 42;
  // Exceed both parallel_particle_threshold and parallel_cell_threshold
  // (65,536) so the test exercises the OpenMP parallel paths.
  const sim::Lattice3D lattice(grid_res, grid_res, grid_res, 1.0f / grid_res);
  const flip::Scenario scenario{.samples = {grid_res, grid_res, grid_res}};
  const int saved_threads = omp_get_max_threads();
  omp_set_dynamic(0);

  auto run_with_threads = [&](flip::TransferMode mode, int threads) {
    omp_set_num_threads(threads);
    flip::Simulation simulation(lattice);
    simulation.transfer_mode = mode;
    simulation.reset(scenario);
    for (int step = 0; step < steps; ++step) simulation.step(dt);
    return simulation;
  };

  for (flip::TransferMode mode :
       {flip::TransferMode::flip, flip::TransferMode::apic}) {
    const auto baseline = run_with_threads(mode, 1);
    REQUIRE(baseline.particles.size() >= flip::parallel_particle_threshold);
    REQUIRE(baseline.grid.cell_types.size() >= flip::parallel_cell_threshold);
    for (int threads : {2, 4}) {
      const auto candidate = run_with_threads(mode, threads);
      REQUIRE(baseline.particles.x == candidate.particles.x);
      REQUIRE(baseline.particles.y == candidate.particles.y);
      REQUIRE(baseline.particles.z == candidate.particles.z);
      REQUIRE(baseline.particles.vx == candidate.particles.vx);
      REQUIRE(baseline.particles.vy == candidate.particles.vy);
      REQUIRE(baseline.particles.vz == candidate.particles.vz);
      REQUIRE(baseline.particles.c_ux == candidate.particles.c_ux);
      REQUIRE(baseline.particles.c_uy == candidate.particles.c_uy);
      REQUIRE(baseline.particles.c_uz == candidate.particles.c_uz);
      REQUIRE(baseline.particles.c_vx == candidate.particles.c_vx);
      REQUIRE(baseline.particles.c_vy == candidate.particles.c_vy);
      REQUIRE(baseline.particles.c_vz == candidate.particles.c_vz);
      REQUIRE(baseline.particles.c_wx == candidate.particles.c_wx);
      REQUIRE(baseline.particles.c_wy == candidate.particles.c_wy);
      REQUIRE(baseline.particles.c_wz == candidate.particles.c_wz);
      REQUIRE(baseline.grid.cell_types == candidate.grid.cell_types);
      REQUIRE(baseline.grid.velocity.u.values ==
              candidate.grid.velocity.u.values);
      REQUIRE(baseline.grid.velocity.v.values ==
              candidate.grid.velocity.v.values);
      REQUIRE(baseline.grid.velocity.w.values ==
              candidate.grid.velocity.w.values);
      REQUIRE(baseline.grid.pressure.values == candidate.grid.pressure.values);
      REQUIRE(baseline.grid.divergence.values ==
              candidate.grid.divergence.values);
      REQUIRE(baseline.grid.weight.u.values == candidate.grid.weight.u.values);
      REQUIRE(baseline.grid.weight.v.values == candidate.grid.weight.v.values);
      REQUIRE(baseline.grid.weight.w.values == candidate.grid.weight.w.values);
      for (const auto *axis : {&candidate.particles.x, &candidate.particles.y,
                               &candidate.particles.z}) {
        REQUIRE(std::ranges::all_of(*axis, [](float value) {
          return std::isfinite(value) && value >= 0.01f && value <= 0.99f;
        }));
      }
    }
  }

  omp_set_num_threads(saved_threads);
}
