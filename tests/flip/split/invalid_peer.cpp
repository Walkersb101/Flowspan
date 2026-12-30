#include <array>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <cstring>
#include <functional>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../../src/flip/split/markers.hpp"
#include "../../../src/flip/split/projection.hpp"
#include "flip/split.hpp"
#include "sync/in_process.hpp"

namespace {

using namespace flip::split_detail;
using sim::sync::Stage;
constexpr float infinity = std::numeric_limits<float>::infinity();
constexpr float not_a_number = std::numeric_limits<float>::quiet_NaN();

// Model a peer on the same step and sequence. Tests replace only typed
// payloads; protocol validation remains active, so failures must come from the
// solver guard.
class ControlledPeer final : public flip::Exchange {
 public:
  std::function<void(Stage, std::vector<std::byte> &)> inject;

  void swap(Stage stage, std::span<const std::byte> outgoing,
            std::vector<std::byte> &incoming) override {
    constexpr std::size_t header_size = sizeof(std::array<std::uint64_t, 4>);
    if (outgoing.size() < header_size)
      throw std::runtime_error("Missing test header");
    std::array<std::uint64_t, 4> header;
    std::memcpy(header.data(), outgoing.data(), header_size);
    header[3] = !header[3];
    std::vector<std::byte> payload(outgoing.begin() + header_size,
                                   outgoing.end());
    if (inject) inject(stage, payload);
    incoming.resize(header_size + payload.size());
    std::memcpy(incoming.data(), header.data(), header_size);
    if (!payload.empty())
      std::memcpy(incoming.data() + header_size, payload.data(),
                  payload.size());
  }
};

template <class T, std::size_t N>
void reply(std::vector<std::byte> &payload, const std::array<T, N> &values) {
  payload.resize(sizeof(values));
  std::memcpy(payload.data(), values.data(), sizeof(values));
}

sim::Particles particle(float x = 0.25f) {
  sim::Particles p;
  p.resize(1);
  p.x[0] = x;
  p.y[0] = p.z[0] = 0.25f;
  return p;
}

}  // namespace

TEST_CASE("Split reset rejects invalid initial marker fields",
          "[split][invalid-peer]") {
  for (int field = 0; field < 6; ++field) {
    for (float invalid : {not_a_number, infinity, -infinity}) {
      auto p = particle();
      std::array fields{&p.x, &p.y, &p.z, &p.vx, &p.vy, &p.vz};
      (*fields[field])[0] = invalid;
      flip::LocalDomain domain(true);
      CHECK_THROWS_AS(domain.reset(p), std::invalid_argument);
    }
  }
  for (float outside : {-0.01f, 1.01f}) {
    auto p = particle(outside);
    std::vector<std::uint64_t> ids;
    CHECK_THROWS_AS(owned_markers(p, true, ids), std::invalid_argument);
  }
}

TEST_CASE("Split deposition validates peer ownership ordering and every field",
          "[split][invalid-peer]") {
  const auto local = particle();
  const std::vector<std::uint64_t> ids{7};
  const Marker valid{8, 0.75f, 0.25f, 0.25f, 1, 2, 3};
  CHECK(deposition_markers(local, ids, std::array{valid}, true).size() == 2);

  auto duplicate = valid;
  duplicate.id = 7;
  CHECK_THROWS_WITH(deposition_markers(local, ids, std::array{duplicate}, true),
                    "Peer sent a locally owned particle ID");
  auto wrong_side = valid;
  wrong_side.x = 0.25f;
  CHECK_THROWS_WITH(
      deposition_markers(local, ids, std::array{wrong_side}, true),
      "Invalid particle data from split peer");
  for (int field = 0; field < 6; ++field) {
    auto invalid = valid;
    std::array fields{&invalid.x,  &invalid.y,  &invalid.z,
                      &invalid.vx, &invalid.vy, &invalid.vz};
    *fields[field] = not_a_number;
    CHECK_THROWS_WITH(deposition_markers(local, ids, std::array{invalid}, true),
                      "Invalid particle data from split peer");
  }
  auto earlier = valid;
  earlier.id = 6;
  CHECK_THROWS_AS(
      deposition_markers(local, ids, std::array{valid, earlier}, true),
      std::runtime_error);
  CHECK_THROWS_AS(
      deposition_markers(local, ids, std::array{valid, valid}, true),
      std::runtime_error);
}

TEST_CASE("Split migration rejects invalid incoming markers and retained IDs",
          "[split][invalid-peer]") {
  const auto local = particle();
  const std::vector<std::uint64_t> ids{7};
  for (const Marker incoming : {Marker{8, 0.75f, 0.25f, 0.25f, 0, 0, 0},
                                Marker{8, 0.25f, 0.25f, 0.25f, infinity, 0, 0},
                                Marker{7, 0.25f, 0.25f, 0.25f, 0, 0, 0}}) {
    ControlledPeer peer;
    peer.inject = [&](Stage stage, auto &payload) {
      if (stage == Stage::migration) reply(payload, std::array{incoming});
    };
    sim::sync::StepExchange exchange(peer, 0, true);
    CHECK_THROWS_AS(migrate_markers(local, ids, true, exchange),
                    std::runtime_error);
    CHECK(local.x == std::vector<float>{0.25f});
  }
}

TEST_CASE("Split advection rejects local and peer nonfinite state",
          "[split][invalid-peer]") {
  for (int field = 0; field < 7; ++field) {
    auto p = particle();
    if (field < 6) {
      std::array fields{&p.x, &p.y, &p.z, &p.vx, &p.vy, &p.vz};
      (*fields[field])[0] = not_a_number;
    }
    ControlledPeer peer;
    peer.inject = [field](Stage, auto &payload) {
      reply(payload, std::array{std::uint8_t(field == 6 ? 0 : 1)});
    };
    sim::sync::StepExchange exchange(peer, 0, true);
    CHECK_THROWS_WITH(advection_momentum(p, {0}, true, exchange),
                      "Nonfinite particle state after split advection");
  }
}

TEST_CASE("Split projection rejects nonfinite local and peer sources",
          "[split][invalid-peer]") {
  for (bool local_fault : {false, true}) {
    flip::MacGrid grid;
    grid.cell_types[grid.pressure.index(1, 1, 1)] = flip::CellType::fluid;
    if (local_fault) grid.velocity.u(2, 1, 1) = not_a_number;
    LocalProjection projection(grid, true);
    ControlledPeer peer;
    peer.inject = [local_fault](Stage stage, auto &payload) {
      if (stage == Stage::convergence)
        reply(payload, std::array{1.0, 0.0, 0.0,
                                  local_fault ? 0.0 : double(infinity), 0.0});
    };
    sim::sync::StepExchange exchange(peer, 0, true);
    CHECK_THROWS_WITH(projection.solve(0.01f, exchange),
                      "Nonfinite split pressure source");
    if (local_fault) CHECK(projection.max_divergence() == double(infinity));
  }
}

TEST_CASE("Split projection rejects a nonfinite peer residual",
          "[split][invalid-peer]") {
  flip::MacGrid grid;
  grid.cell_types[grid.pressure.index(1, 1, 1)] = flip::CellType::fluid;
  grid.velocity.u(2, 1, 1) = 1;
  LocalProjection projection(grid, true);
  ControlledPeer peer;
  bool residual_requested = false;
  peer.inject = [&](Stage stage, auto &payload) {
    if (stage == Stage::convergence && payload.size() == sizeof(double)) {
      residual_requested = true;
      reply(payload, std::array{double(infinity)});
    }
  };
  sim::sync::StepExchange exchange(peer, 0, true);
  CHECK_THROWS_WITH(projection.solve(0.01f, exchange),
                    "Nonfinite split pressure residual");
  CHECK(residual_requested);
}

TEST_CASE(
    "Split diagnostics failure preserves published state and permits retry",
    "[split][invalid-peer]") {
  flip::LocalDomain domain(true);
  domain.reset({});
  ControlledPeer peer;
  bool diagnostics_requested = false;
  bool fail_diagnostics = true;
  peer.inject = [&](Stage stage, auto &payload) {
    const std::size_t n = static_cast<std::size_t>(domain.resolution());
    // The left owner sends one extra normal-velocity face column.
    if (stage == Stage::velocity && payload.size() != halo * n * n &&
        payload.size() != halo * n * n * sizeof(float))
      payload.resize(payload.size() - n * n * sizeof(float));
    if (stage == Stage::diagnostics && fail_diagnostics) {
      diagnostics_requested = true;
      reply(payload, std::array<double, 7>{infinity, 0, 0, 0, 0, 0, 0});
    }
  };
  CHECK_THROWS_WITH(domain.step(0.01f, peer),
                    "Nonfinite result in split timestep");
  CHECK(diagnostics_requested);
  CHECK(domain.particles().size() == 0);
  CHECK(domain.ids().empty());
  CHECK(domain.pressure_exchanges() == 0);
  CHECK(domain.max_divergence() == 0);
  CHECK(domain.flux_mismatch() == 0);
  CHECK(domain.volume_flux() == 0);
  CHECK(domain.pressure_impulse() == 0);
  CHECK(domain.advected_momentum() == std::array<double, 3>{});
  // Retry using the same endpoint after removing the diagnostics fault.
  fail_diagnostics = false;
  CHECK_NOTHROW(domain.step(0.01f, peer));
}

TEST_CASE("Split rejects mismatched transfer modes before exchanging markers",
          "[split][invalid-peer]") {
  flip::LocalDomain left(true, 8), right(false, 8);
  left.set_transfer_mode(flip::TransferMode::apic);
  left.initialize_volume_fraction({0, 0, 0}, {0.5f, 0.5f, 1});
  const auto before = left.volume_fraction().values;
  const auto step = [&] {
    sim::sync::run_in_process([&](auto &peer) { left.step(0.01f, peer); },
                              [&](auto &peer) { right.step(0.01f, peer); });
  };
  CHECK_THROWS_WITH(step(), "Split peers have different transfer modes");
  CHECK(left.volume_fraction().values == before);
  right.set_transfer_mode(flip::TransferMode::apic);
  CHECK_NOTHROW(step());
}

TEST_CASE("Split restores VOF after a fault following the first halo write",
          "[split][invalid-peer]") {
  flip::LocalDomain domain(true, 8);
  domain.set_transfer_mode(flip::TransferMode::apic);
  domain.reset(particle());
  const auto before = domain.volume_fraction().values;
  int velocity_swaps = 0;
  ControlledPeer peer;
  peer.inject = [&](Stage stage, auto &payload) {
    if (stage == Stage::convergence && payload.size() == 2) {
      payload[1] = std::byte{1};  // Advertise a wet peer.
    } else if (stage == Stage::particles) {
      payload.clear();  // The peer has no markers.
    } else if (stage == Stage::velocity) {
      if (++velocity_swaps == 1) {
        // First VOF exchange wets the dry endpoint's halo.
        const std::vector<float> wet(payload.size() / sizeof(float), 1.0f);
        std::memcpy(payload.data(), wet.data(), payload.size());
        return;
      }
      const auto &f = domain.volume_fraction().values;
      if (std::accumulate(f.begin(), f.end(), 0.0) <= 0.0)
        throw std::runtime_error("VOF halo was not updated before fault");
      throw std::runtime_error("Injected early halo failure");
    }
  };
  CHECK_THROWS_WITH(domain.step(0.01f, peer), "Injected early halo failure");
  CHECK(domain.volume_fraction().values == before);
  CHECK(domain.particles().x == std::vector{0.25f});
  CHECK(domain.ids() == std::vector<std::uint64_t>{0});
}

TEST_CASE(
    "Split preserves every APIC affine component in reset and seam packets",
    "[split][apic]") {
  auto global = particle(0.49f);
  const std::array affine{1.0f,  -2.0f, 3.0f,  -4.0f, 5.0f,
                          -6.0f, 7.0f,  -8.0f, 9.0f};
  const std::array columns{&global.c_ux, &global.c_uy, &global.c_uz,
                           &global.c_vx, &global.c_vy, &global.c_vz,
                           &global.c_wx, &global.c_wy, &global.c_wz};
  for (std::size_t c = 0; c < affine.size(); ++c) (*columns[c])[0] = affine[c];
  const auto stored_affine = [](const sim::Particles &p) {
    return std::array{p.c_ux.at(0), p.c_uy.at(0), p.c_uz.at(0),
                      p.c_vx.at(0), p.c_vy.at(0), p.c_vz.at(0),
                      p.c_wx.at(0), p.c_wy.at(0), p.c_wz.at(0)};
  };

  flip::LocalDomain donor(true, 8);
  donor.set_transfer_mode(flip::TransferMode::apic);
  donor.reset(global);
  REQUIRE(stored_affine(donor.particles()) == affine);

  const auto halo =
      nearby_markers(donor.particles(), donor.ids(), true, 0.125f);
  REQUIRE(halo.size() == 1);
  CHECK(stored_affine(deposition_markers({}, {}, halo, false)) == affine);
  auto invalid = halo.front();
  invalid.affine[8] = not_a_number;
  CHECK_THROWS_AS(deposition_markers({}, {}, std::array{invalid}, false),
                  std::runtime_error);

  auto crossed = donor.particles();
  crossed.x[0] = 0.51f;
  MarkerMigration left, right;
  sim::sync::run_in_process(
      [&](auto &peer) {
        sim::sync::StepExchange exchange(peer, 0, true);
        left = migrate_markers(crossed, donor.ids(), true, exchange);
      },
      [&](auto &peer) {
        sim::sync::StepExchange exchange(peer, 0, false);
        right = migrate_markers({}, {}, false, exchange);
      });
  CHECK(left.particles.size() == 0);
  REQUIRE(right.ids == std::vector<std::uint64_t>{0});
  CHECK(stored_affine(right.particles) == affine);
}
