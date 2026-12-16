#include "flip/chimera_peer.hpp"

#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <numbers>

#include "../invariants.hpp"
#include "sync/in_process.hpp"

TEST_CASE("ChimeraPeer runs 45-degree 2:1 multirate across two exchange peers",
          "[flip][chimera][split]") {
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

  std::size_t final_count0 = 0, final_count1 = 0;
  std::size_t total_received_by_bottom = 0;
  double initial_energy = 0.0;
  double final_energy0 = 0.0, final_energy1 = 0.0;
  float max_speed0 = 0.0f, max_speed1 = 0.0f;
  float max_div0 = 0.0f, max_div1 = 0.0f;

  sim::sync::run_in_process(
      [&](sim::sync::Exchange &exchange) {
        flip::ChimeraPeer peer0(0, bottom, top, exchange);
        peer0.seed_block_from_rank(1, {0.06f, 0.40f, 0.05f},
                                   {0.28f, 0.65f, 0.30f}, {8, 16, 8});
        for (int step = 0; step < 30; ++step) {
          const auto stats = peer0.step_window(0.01f);
          total_received_by_bottom += stats.markers_received;
          max_div0 = std::max(max_div0, stats.max_abs_divergence);
          max_speed0 =
              std::max(max_speed0, peer0.simulation().diagnostics().max_speed);
        }
        final_count0 = peer0.simulation().particles.size();
        final_energy0 = flip::test::specific_mechanical_energy(
            peer0.simulation().particles, bottom.transform);
      },
      [&](sim::sync::Exchange &exchange) {
        flip::ChimeraPeer peer1(1, top, bottom, exchange);
        peer1.seed_block_from_rank(1, {0.06f, 0.40f, 0.05f},
                                   {0.28f, 0.65f, 0.30f}, {8, 16, 8});
        initial_energy = flip::test::specific_mechanical_energy(
            peer1.simulation().particles, top.transform);
        for (int step = 0; step < 30; ++step) {
          const auto stats = peer1.step_window(0.01f);
          max_div1 = std::max(max_div1, stats.max_abs_divergence);
          max_speed1 =
              std::max(max_speed1, peer1.simulation().diagnostics().max_speed);
        }
        final_count1 = peer1.simulation().particles.size();
        final_energy1 = flip::test::specific_mechanical_energy(
            peer1.simulation().particles, top.transform);
      });

  REQUIRE(final_count0 + final_count1 == 1024);
  CHECK(total_received_by_bottom > 0);
  CHECK(max_div0 < 5e-3f);
  CHECK(max_div1 < 5e-3f);
  CHECK(max_speed0 < 6.0f);
  CHECK(max_speed1 < 6.0f);
  CHECK(final_energy0 + final_energy1 <= initial_energy * 1.15);
}
