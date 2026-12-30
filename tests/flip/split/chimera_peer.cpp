#include "flip/chimera_peer.hpp"

#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <numbers>
#include <numeric>

#include "../invariants.hpp"
#include "flip/plic.hpp"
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

TEST_CASE("ChimeraPeer transfers PLIC liquid into a dry exchange peer",
          "[flip][plic][chimera][split]") {
  const auto identity = sim::RigidTransform3D::identity();
  const flip::ChimeraDomainSpec left{sim::Lattice3D(4, 8, 8, 0.125f), identity,
                                     1};
  const flip::ChimeraDomainSpec right{
      sim::Lattice3D(4, 8, 8, 0.125f, {0.5f, 0.0f, 0.0f}), identity, 2};
  flip::ChimeraOptions opts;
  opts.transfer_mode = flip::TransferMode::apic;
  opts.world_gravity = {};
  std::size_t received = 0;
  double initial_receiver_volume = 0.0;
  double first_receiver_volume = 0.0;
  double second_receiver_volume = 0.0;
  bool receiver_evolved = false;

  sim::sync::run_in_process(
      [&](auto &exchange) {
        flip::ChimeraPeer donor(0, left, right, exchange, opts);
        donor.seed_block_from_rank(0, {0.25f, 0.25f, 0.25f},
                                   {0.25f, 0.5f, 0.5f}, {8, 12, 12},
                                   {1.0f, 0.0f, 0.0f});
        flip::initialize_volume_fraction(
            donor.simulation().grid.volume_fraction, {0.25f, 0.25f, 0.25f},
            {0.5f, 0.75f, 0.75f});
        donor.step_window(0.025f);
        donor.step_window(0.025f);
      },
      [&](auto &exchange) {
        flip::ChimeraPeer receiver(1, right, left, exchange, opts);
        const auto &f = receiver.simulation().grid.volume_fraction.values;
        initial_receiver_volume = std::accumulate(f.begin(), f.end(), 0.0);
        received = receiver.step_window(0.025f).markers_received;
        const auto after_handoff = f;
        first_receiver_volume = std::accumulate(f.begin(), f.end(), 0.0);
        receiver.step_window(0.025f);
        receiver_evolved = f != after_handoff;
        second_receiver_volume = std::accumulate(f.begin(), f.end(), 0.0);
      });
  CHECK(initial_receiver_volume == 0.0);
  CHECK(received > 0);
  CHECK(first_receiver_volume > 0.0);
  CHECK(second_receiver_volume > 0.0);
  CHECK(receiver_evolved);
}
