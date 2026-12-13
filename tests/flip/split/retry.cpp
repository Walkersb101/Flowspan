#include "flip/split.hpp"
#include "sync/in_process.hpp"

#include <catch2/catch_test_macros.hpp>

#include <array>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <vector>

namespace {

struct State {
    sim::Particles particles;
    std::vector<std::uint64_t> ids;
    int pressure_exchanges;
    std::array<double, 7> diagnostics;
};

State state(const flip::LocalDomain &domain) {
    const auto &momentum = domain.advected_momentum();
    return {domain.particles(), domain.ids(), domain.pressure_exchanges(),
            {domain.flux_mismatch(), domain.max_divergence(), domain.volume_flux(),
             domain.pressure_impulse(), momentum[0], momentum[1], momentum[2]}};
}

void check_state(const flip::LocalDomain &domain, const State &expected) {
    const auto actual = state(domain);
    CHECK(actual.particles.x == expected.particles.x);
    CHECK(actual.particles.y == expected.particles.y);
    CHECK(actual.particles.z == expected.particles.z);
    CHECK(actual.particles.vx == expected.particles.vx);
    CHECK(actual.particles.vy == expected.particles.vy);
    CHECK(actual.particles.vz == expected.particles.vz);
    CHECK(actual.ids == expected.ids);
    CHECK(actual.pressure_exchanges == expected.pressure_exchanges);
    CHECK(actual.diagnostics == expected.diagnostics);
}

sim::Particles markers() {
    sim::Particles result;
    result.x = {0.49f, 0.51f, 0.30f, 0.70f};
    result.y = {0.30f, 0.70f, 0.40f, 0.60f};
    result.z = {0.20f, 0.80f, 0.35f, 0.65f};
    result.vx = {8, -8, 0.3f, -0.2f};
    result.vy = {0.2f, -0.3f, 0.1f, -0.1f};
    result.vz = {-0.1f, 0.2f, -0.2f, 0.3f};
    return result;
}

struct Trace {
    std::vector<std::uint64_t> steps;
    bool migration_failed = false;
    bool markers_advected = false;
};

// Each endpoint owns its trace; assertions run only after both workers join.
class ObservedExchange final : public flip::Exchange {
public:
    ObservedExchange(flip::Exchange &transport, const flip::LocalDomain &domain,
                     Trace &trace, bool fail_migration)
        : transport(transport), domain(domain), trace(trace),
          fail_migration(fail_migration), initial_x(domain.particles().x) {}

    void swap(flip::Stage stage, std::span<const std::byte> outgoing,
              std::vector<std::byte> &incoming) override {
        // StepExchange's wire header is step, sequence, stage, sender side.
        std::array<std::uint64_t, 4> header;
        if (outgoing.size() < sizeof(header))
            throw std::runtime_error("Missing split exchange header in retry test");
        std::memcpy(header.data(), outgoing.data(), sizeof(header));
        if (header[1] == 0) trace.steps.push_back(header[0]);
        if (fail_migration && stage == flip::Stage::migration) {
            trace.migration_failed = true;
            trace.markers_advected = domain.particles().x != initial_x;
            // Do not swallow this exception: run_in_process cancels the peer's
            // rendezvous, including when it is still finishing the prior stage.
            throw std::runtime_error("Injected migration failure");
        }
        transport.swap(stage, outgoing, incoming);
    }

private:
    flip::Exchange &transport;
    const flip::LocalDomain &domain;
    Trace &trace;
    bool fail_migration;
    std::vector<float> initial_x;
};

void step(flip::LocalDomain &left, flip::LocalDomain &right, float left_dt,
          float right_dt, std::array<Trace, 2> &traces, int failing_side = -1) {
    sim::sync::run_in_process(
        [&](flip::Exchange &transport) {
            ObservedExchange exchange(transport, left, traces[0], failing_side == 0);
            left.step(left_dt, exchange);
        },
        [&](flip::Exchange &transport) {
            ObservedExchange exchange(transport, right, traces[1], failing_side == 1);
            right.step(right_dt, exchange);
        });
}

} // namespace

TEST_CASE("Split migration failure preserves state and permits retry", "[split][retry]") {
    int failing_side = 0;
    SECTION("left endpoint fails") { failing_side = 0; }
    SECTION("right endpoint fails") { failing_side = 1; }

    flip::LocalDomain left(true), right(false), clean_left(true), clean_right(false);
    const auto initial = markers();
    for (auto *domain : {&left, &right, &clean_left, &clean_right}) domain->reset(initial);
    std::array<Trace, 2> traces, clean_traces;
    // Start with published, nontrivial diagnostics rather than only reset values.
    step(left, right, 0.0001f, 0.0001f, traces);
    step(clean_left, clean_right, 0.0001f, 0.0001f, clean_traces);
    const auto before_left = state(left), before_right = state(right);

    constexpr float dt = 0.02f;
    REQUIRE_THROWS_AS(step(left, right, dt, dt, traces, failing_side), std::runtime_error);
    CHECK(traces[failing_side].migration_failed);
    CHECK(traces[failing_side].markers_advected);
    check_state(left, before_left);
    check_state(right, before_right);

    // Reuse the same LocalDomain endpoints, including their private clocks.
    step(left, right, dt, dt, traces);
    step(clean_left, clean_right, dt, dt, clean_traces);
    check_state(left, state(clean_left));
    check_state(right, state(clean_right));
    CHECK(left.ids() != before_left.ids);
    CHECK(right.ids() != before_right.ids);

    step(left, right, dt, dt, traces);
    step(clean_left, clean_right, dt, dt, clean_traces);
    check_state(left, state(clean_left));
    check_state(right, state(clean_right));
    for (const auto &trace : traces)
        CHECK(trace.steps == std::vector<std::uint64_t>{0, 1, 1, 2});
}

TEST_CASE("Unequal split timesteps preserve both endpoints for retry", "[split][retry]") {
    flip::LocalDomain left(true), right(false), clean_left(true), clean_right(false);
    const auto initial = markers();
    for (auto *domain : {&left, &right, &clean_left, &clean_right}) domain->reset(initial);
    std::array<Trace, 2> traces, clean_traces;
    constexpr float dt = 0.004f;
    step(left, right, dt, dt, traces);
    step(clean_left, clean_right, dt, dt, clean_traces);
    const auto before_left = state(left), before_right = state(right);

    REQUIRE_THROWS_AS(step(left, right, dt, 2 * dt, traces), std::invalid_argument);
    check_state(left, before_left);
    check_state(right, before_right);
    for (int next = 0; next < 2; ++next) {
        step(left, right, dt, dt, traces);
        step(clean_left, clean_right, dt, dt, clean_traces);
        check_state(left, state(clean_left));
        check_state(right, state(clean_right));
    }
    for (const auto &trace : traces)
        CHECK(trace.steps == std::vector<std::uint64_t>{0, 1, 1, 2});
}
