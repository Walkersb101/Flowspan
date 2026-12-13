#include "flip/split.hpp"
#include "../../../src/flip/split/markers.hpp"
#include "../../../src/flip/split/projection.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>

#include <array>
#include <cstring>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using namespace flip::split_detail;
using sim::sync::Stage;
constexpr float infinity = std::numeric_limits<float>::infinity();
constexpr float not_a_number = std::numeric_limits<float>::quiet_NaN();

// Model a peer on the same step and sequence. Tests replace only typed payloads;
// protocol validation remains active, so failures must come from the solver guard.
class ControlledPeer final : public flip::Exchange {
public:
    std::function<void(Stage, std::vector<std::byte> &)> inject;

    void swap(Stage stage, std::span<const std::byte> outgoing,
              std::vector<std::byte> &incoming) override {
        constexpr std::size_t header_size = sizeof(std::array<std::uint64_t, 4>);
        if (outgoing.size() < header_size) throw std::runtime_error("Missing test header");
        std::array<std::uint64_t, 4> header;
        std::memcpy(header.data(), outgoing.data(), header_size);
        header[3] = !header[3];
        std::vector<std::byte> payload(outgoing.begin() + header_size, outgoing.end());
        if (inject) inject(stage, payload);
        incoming.resize(header_size + payload.size());
        std::memcpy(incoming.data(), header.data(), header_size);
        if (!payload.empty())
            std::memcpy(incoming.data() + header_size, payload.data(), payload.size());
    }
};

template<class T, std::size_t N>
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

} // namespace

TEST_CASE("Split reset rejects invalid initial marker fields", "[split][invalid-peer]") {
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

TEST_CASE("Split deposition validates peer ownership ordering and every field", "[split][invalid-peer]") {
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
    CHECK_THROWS_WITH(deposition_markers(local, ids, std::array{wrong_side}, true),
                      "Invalid particle data from split peer");
    for (int field = 0; field < 6; ++field) {
        auto invalid = valid;
        std::array fields{&invalid.x, &invalid.y, &invalid.z,
                          &invalid.vx, &invalid.vy, &invalid.vz};
        *fields[field] = not_a_number;
        CHECK_THROWS_WITH(deposition_markers(local, ids, std::array{invalid}, true),
                          "Invalid particle data from split peer");
    }
    auto earlier = valid;
    earlier.id = 6;
    CHECK_THROWS_AS(deposition_markers(local, ids, std::array{valid, earlier}, true),
                    std::runtime_error);
    CHECK_THROWS_AS(deposition_markers(local, ids, std::array{valid, valid}, true),
                    std::runtime_error);
}

TEST_CASE("Split migration rejects invalid incoming markers and retained IDs", "[split][invalid-peer]") {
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
        CHECK_THROWS_AS(migrate_markers(local, ids, true, exchange), std::runtime_error);
        CHECK(local.x == std::vector<float>{0.25f});
    }
}

TEST_CASE("Split advection rejects local and peer nonfinite state", "[split][invalid-peer]") {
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

TEST_CASE("Split projection rejects nonfinite local and peer sources", "[split][invalid-peer]") {
    for (bool local_fault : {false, true}) {
        // A full tank supplies sufficient storage; batch one aliases the split
        // pressure layout, while wider batches copy masks from the grid layout.
        flip::MacGrid grid;
        grid.cell_types[flip::pressure_batch == 1 ? (n + 1) * pressure_width + 1
                                              : grid.pressure.index(1, 1, 1)] = flip::CellType::fluid;
        if (local_fault) grid.velocity.u(2, 1, 1) = not_a_number;
        LocalProjection projection(grid, true);
        ControlledPeer peer;
        peer.inject = [local_fault](Stage stage, auto &payload) {
            if (stage == Stage::convergence)
                reply(payload, std::array{1.0f, local_fault ? 0.0f : infinity});
        };
        sim::sync::StepExchange exchange(peer, 0, true);
        CHECK_THROWS_WITH(projection.solve(0.01f, exchange), "Nonfinite split pressure source");
        if (local_fault) CHECK(projection.max_divergence() == infinity);
    }
}

TEST_CASE("Split projection rejects a nonfinite peer residual", "[split][invalid-peer]") {
    flip::MacGrid grid;
    grid.cell_types[flip::pressure_batch == 1 ? (n + 1) * pressure_width + 1
                                              : grid.pressure.index(1, 1, 1)] = flip::CellType::fluid;
    grid.velocity.u(2, 1, 1) = 1;
    LocalProjection projection(grid, true);
    ControlledPeer peer;
    bool residual_requested = false;
    peer.inject = [&](Stage stage, auto &payload) {
        if (stage == Stage::convergence && payload.size() == sizeof(float)) {
            residual_requested = true;
            reply(payload, std::array{infinity});
        }
    };
    sim::sync::StepExchange exchange(peer, 0, true);
    CHECK_THROWS_WITH(projection.solve(0.01f, exchange), "Nonfinite split pressure residual");
    CHECK(residual_requested);
}

TEST_CASE("Split diagnostics failure preserves published state and permits retry", "[split][invalid-peer]") {
    flip::LocalDomain domain(true);
    domain.reset({});
    ControlledPeer peer;
    bool diagnostics_requested = false;
    bool fail_diagnostics = true;
    peer.inject = [&](Stage stage, auto &payload) {
        // The left owner sends one extra normal-velocity face column.
        if (stage == Stage::velocity && payload.size() != halo * n * n)
            payload.resize(payload.size() - n * n * sizeof(float));
        if (stage == Stage::diagnostics && fail_diagnostics) {
            diagnostics_requested = true;
            reply(payload, std::array<double, 7>{infinity, 0, 0, 0, 0, 0, 0});
        }
    };
    CHECK_THROWS_WITH(domain.step(0.01f, peer), "Nonfinite result in split timestep");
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
