#include "flip/simulation.hpp"
#include "sim/piston.hpp"
#include "sync/time_window.hpp"

#include <catch2/catch_test_macros.hpp>
#include <omp.h>
#include <stdexcept>
#include <tuple>
#include <vector>

TEST_CASE("An explicit impulse exchange conserves momentum across local step rates", "[coupling]") {
    struct Body { double mass, position, momentum; };
    struct Parcel { double mass, position, velocity; };
    Body body{2.0, 0.0, 6.0};
    std::vector<Parcel> parcels{{1.0, 0.0, 0.0}, {3.0, 0.0, 0.0}};

    // Positive impulse is momentum delivered along +x to the parcels, in kg m/s.
    // Halve the initial slip using the inverse masses of the two participants.
    const auto exchange = [](sim::TimeWindow, Body &body, std::vector<Parcel> &parcels) {
        double mass = 0;
        double momentum = 0;
        for (const auto &parcel : parcels) {
            mass += parcel.mass;
            momentum += parcel.mass * parcel.velocity;
        }
        const double slip = body.momentum / body.mass - momentum / mass;
        const double impulse = 0.5 * slip / (1 / body.mass + 1 / mass);
        body.momentum -= impulse;
        for (auto &parcel : parcels) parcel.velocity += impulse / mass;
        return true;
    };
    const auto drift_body = [](sim::TimeWindow window, Body &trial) {
        return sim::advance_window(window, 0.375, [&](double dt) {
            trial.position += dt * trial.momentum / trial.mass;
            return true;
        });
    };
    int local_steps = 0;
    const auto drift_parcels = [&](sim::TimeWindow window, std::vector<Parcel> &trial) {
        return sim::advance_window(window, 0.125, [&](double dt) {
            ++local_steps;
            for (auto &parcel : trial) parcel.position += dt * parcel.velocity;
            return true;
        });
    };

    SECTION("An accepted window drifts both representations for the full duration") {
        REQUIRE(sim::advance_coupled_window({0.75}, body, parcels, exchange,
                                            drift_body, drift_parcels));
        REQUIRE(local_steps == 6);
        REQUIRE(body.position == 1.5);
        double momentum = body.momentum;
        for (const auto &parcel : parcels) {
            REQUIRE(parcel.position == 0.375);
            momentum += parcel.mass * parcel.velocity;
        }
        REQUIRE(momentum == 6.0);
    }

    SECTION("A rejected window discards exchange and both trial advances") {
        const auto reject_after_drift = [&](sim::TimeWindow window, std::vector<Parcel> &trial) {
            drift_parcels(window, trial);
            return false;
        };
        REQUIRE_FALSE(sim::advance_coupled_window({0.75}, body, parcels, exchange,
                                                  drift_body, reject_after_drift));
        REQUIRE(local_steps == 6);
        REQUIRE(body.position == 0);
        REQUIRE(body.momentum == 6);
        for (const auto &parcel : parcels) {
            REQUIRE(parcel.position == 0);
            REQUIRE(parcel.velocity == 0);
        }
    }
}
namespace {

void require_same_fluid(const flip::Simulation &actual, const flip::Simulation &expected) {
    const auto &a = actual.particles;
    const auto &b = expected.particles;
    REQUIRE(a.x == b.x);
    REQUIRE(a.y == b.y);
    REQUIRE(a.z == b.z);
    REQUIRE(a.vx == b.vx);
    REQUIRE(a.vy == b.vy);
    REQUIRE(a.vz == b.vz);
    const auto require_same_faces = [](const sim::StaggeredFaces &a, const sim::StaggeredFaces &b) {
        REQUIRE(a.u.values == b.u.values);
        REQUIRE(a.v.values == b.v.values);
        REQUIRE(a.w.values == b.w.values);
    };
    require_same_faces(actual.grid.velocity, expected.grid.velocity);
    require_same_faces(actual.grid.previous, expected.grid.previous);
    require_same_faces(actual.grid.weight, expected.grid.weight);
    REQUIRE(actual.grid.pressure.values == expected.grid.pressure.values);
    REQUIRE(actual.grid.divergence.values == expected.grid.divergence.values);
    REQUIRE(actual.grid.cell_types == expected.grid.cell_types);
    REQUIRE(actual.flip_ratio == expected.flip_ratio);
    REQUIRE(actual.scenario().origin == expected.scenario().origin);
    REQUIRE(actual.scenario().size == expected.scenario().size);
    REQUIRE(actual.scenario().samples == expected.scenario().samples);
    REQUIRE(actual.scenario().velocity == expected.scenario().velocity);
}

} // namespace
TEST_CASE("A rejected FLIP and piston window replays from the accepted boundary", "[coupling]") {
    using Windows = sim::CoupledWindows<flip::Simulation, sim::Piston, std::vector<double>>;
    const int original_threads = omp_get_max_threads();
    for (int threads : {1, 4}) {
        CAPTURE(threads);
        omp_set_num_threads(threads);
        const Windows::State initial{flip::Simulation{}, sim::Piston(2, 0.25, 0.5), {}};
        Windows replay(initial), clean(initial);
        constexpr sim::TimeWindow window{1.0 / 32};
        const auto exchange = [](sim::TimeWindow, double start, flip::Simulation &fluid,
                                 sim::Piston &, std::vector<double> &history) {
            history.push_back(start);
            fluid.flip_ratio -= 0.125f;
            return true;
        };
        int fluid_steps = 0, piston_steps = 0;
        const auto advance_fluid = [&](sim::TimeWindow w, flip::Simulation &fluid) {
            return sim::advance_window(w, 1.0 / 128, [&](double dt) {
                fluid.step(static_cast<float>(dt));
                ++fluid_steps;
                return true;
            });
        };
        const auto advance_piston = [&](sim::TimeWindow w, sim::Piston &piston) {
            return sim::advance_window(w, 1.0 / 64, [&](double dt) {
                piston.step(dt, -2);
                ++piston_steps;
                return true;
            });
        };
        const auto accept = [](const Windows::State &) { return true; };
        using Frame = std::tuple<double, double, float>;
        std::vector<Frame> replay_output, clean_output;
        const auto run = [&](Windows &driver, std::vector<Frame> &output, auto accept_trial) {
            if (!driver.advance(window, exchange, advance_fluid, advance_piston, accept_trial))
                return false;
            const auto &state = driver.accepted();
            output.emplace_back(state.time_seconds, state.second.position_m(),
                                state.first.diagnostics().max_abs_divergence);
            return true;
        };
        REQUIRE(run(replay, replay_output, accept));
        REQUIRE(run(clean, clean_output, accept));
        const auto &boundary = replay.accepted();
        const auto saved = boundary;
        REQUIRE(saved.time_seconds == window.duration_seconds);
        REQUIRE(saved.exchange_history == std::vector<double>{0});
        const auto check_trial = [&](const Windows::State &trial) {
            REQUIRE(trial.time_seconds == 2 * window.duration_seconds);
            REQUIRE(trial.exchange_history == std::vector<double>{0, window.duration_seconds});
            REQUIRE(trial.first.particles.y != saved.first.particles.y);
            REQUIRE(trial.second.position_m() != saved.second.position_m());
        };

        for (bool throw_on_trial : {false, true}) {
            fluid_steps = piston_steps = 0;
            const auto reject = [&](const Windows::State &trial) {
                check_trial(trial);
                if (throw_on_trial) throw std::runtime_error("Trial failed");
                return false;
            };
            if (throw_on_trial)
                REQUIRE_THROWS_AS(run(replay, replay_output, reject), std::runtime_error);
            else
                REQUIRE_FALSE(run(replay, replay_output, reject));
            REQUIRE(fluid_steps == 4);
            REQUIRE(piston_steps == 2);
            REQUIRE(&replay.accepted() == &boundary);
            REQUIRE(boundary.time_seconds == saved.time_seconds);
            REQUIRE(boundary.exchange_history == saved.exchange_history);
            REQUIRE(boundary.second.position_m() == saved.second.position_m());
            REQUIRE(boundary.second.velocity_m_per_s() == saved.second.velocity_m_per_s());
            REQUIRE(boundary.first.timings.gravity_ms == saved.first.timings.gravity_ms);
            REQUIRE(boundary.first.timings.advection_ms == saved.first.timings.advection_ms);
            REQUIRE(boundary.first.timings.collisions_ms == saved.first.timings.collisions_ms);
            REQUIRE(boundary.first.timings.particle_to_grid_ms ==
                    saved.first.timings.particle_to_grid_ms);
            REQUIRE(boundary.first.timings.projection_ms == saved.first.timings.projection_ms);
            REQUIRE(boundary.first.timings.grid_to_particle_ms ==
                    saved.first.timings.grid_to_particle_ms);
            REQUIRE(replay_output == clean_output);
            require_same_fluid(boundary.first, saved.first);
        }

        for (int accepted_window = 0; accepted_window < 2; ++accepted_window) {
            REQUIRE(run(replay, replay_output, accept));
            REQUIRE(run(clean, clean_output, accept));
            const auto &retried = replay.accepted();
            const auto &reference = clean.accepted();
            REQUIRE(retried.time_seconds == reference.time_seconds);
            REQUIRE(retried.exchange_history == reference.exchange_history);
            REQUIRE(retried.second.position_m() == reference.second.position_m());
            REQUIRE(retried.second.velocity_m_per_s() == reference.second.velocity_m_per_s());
            REQUIRE(replay_output == clean_output);
            require_same_fluid(retried.first, reference.first);
        }
        REQUIRE(replay.accepted().time_seconds == 3 * window.duration_seconds);
        REQUIRE(replay_output.size() == 3);
    }
    omp_set_num_threads(original_threads);
}

TEST_CASE("Time windows reject invalid clocks and excessive step counts", "[sync]") {
    auto accept = [](double) { return true; };
    CHECK_THROWS_AS(sim::advance_window({-1}, 1, accept), std::invalid_argument);
    CHECK_THROWS_AS(sim::advance_window({1}, 0, accept), std::invalid_argument);
    CHECK_THROWS_AS(sim::advance_window({1}, 1e-30, accept), std::length_error);
    CHECK(sim::advance_window({0}, 1, [](double) { return false; }));
    CHECK_FALSE(sim::advance_window({1}, 1, [](double) { return false; }));

    int a = 1, b = 2;
    auto ok = [](auto &&...) { return true; };
    CHECK_THROWS_AS(sim::advance_coupled_window({1}, a, a, ok, ok, ok), std::invalid_argument);
    CHECK_THROWS_AS(sim::advance_coupled_window({0}, a, b, ok, ok, ok), std::invalid_argument);
    using Windows = sim::CoupledWindows<int, int, int>;
    CHECK_THROWS_AS(Windows({a, b, 0, -1}), std::invalid_argument);
    Windows windows({a, b, 0, 1e20});
    CHECK_THROWS_AS(windows.advance({1}, ok, ok, ok, ok), std::invalid_argument);
}

TEST_CASE("A rejected exchange discards both trial states before advancing", "[sync]") {
    sim::CoupledWindows<int, int, int> windows({1, 2, 3, 0});
    auto reject = [](sim::TimeWindow, double, int &a, int &b, int &history) {
        a = b = history = 99;
        return false;
    };
    auto never = [](auto &&...) {
        FAIL("A rejected exchange must stop the window");
        return true;
    };
    CHECK_FALSE(windows.advance({0.25}, reject, never, never, never));
    const auto &state = windows.accepted();
    CHECK(state.first == 1);
    CHECK(state.second == 2);
    CHECK(state.exchange_history == 3);
    CHECK(state.time_seconds == 0);
}
