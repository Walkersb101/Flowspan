#include "flip/parallel.hpp"
#include "flip/simulation.hpp"

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <limits>
#include <omp.h>
#include <ranges>
#include <stdexcept>

TEST_CASE("Fields use x-fastest indexing", "[grid]") {
    flip::Field3D field(2, 3, 4);
    REQUIRE(field.values.size() == 24);
    field(1, 2, 3) = 7;
    REQUIRE(field.values[23] == 7);
}

TEST_CASE("Fields reject invalid or oversized dimensions", "[grid]") {
    REQUIRE_THROWS_AS(flip::Field3D(0, 3, 4), std::invalid_argument);
    REQUIRE_THROWS_AS(
        flip::Field3D(std::numeric_limits<int>::max(), std::numeric_limits<int>::max(), 4),
        std::length_error);
}

TEST_CASE("Simulation seeds particles and a staggered grid", "[simulation]") {
    flip::Simulation simulation;
    REQUIRE(simulation.particles.size() == 8000);
    REQUIRE(simulation.grid.u.nx == 33);
    REQUIRE(simulation.grid.v.ny == 33);
    REQUIRE(simulation.grid.w.nz == 33);
}

TEST_CASE("Steps reject invalid time steps and mismatched arrays", "[simulation]") {
    flip::Simulation simulation;
    REQUIRE_THROWS_AS(simulation.step(0), std::invalid_argument);
    REQUIRE_THROWS_AS(simulation.step(-1), std::invalid_argument);
    REQUIRE_THROWS_AS(simulation.step(std::numeric_limits<float>::quiet_NaN()),
                      std::invalid_argument);
    REQUIRE_THROWS_AS(simulation.step(std::numeric_limits<float>::infinity()),
                      std::invalid_argument);
    simulation.particles.vx.pop_back();
    REQUIRE_THROWS_AS(simulation.step(0.01f), std::invalid_argument);
    REQUIRE_THROWS_AS(simulation.diagnostics(), std::invalid_argument);
}

TEST_CASE("Gravity updates velocity before advection", "[simulation]") {
    flip::Simulation simulation;
    constexpr float dt = 1.0f / 120;
    const float y0 = simulation.particles.y[0];
    simulation.step(dt);
    REQUIRE_THAT(simulation.particles.vy[0], Catch::Matchers::WithinAbs(-9.81f * dt, 1e-6));
    REQUIRE_THAT(simulation.particles.y[0], Catch::Matchers::WithinAbs(y0 - 9.81f * dt * dt, 1e-6));
}

TEST_CASE("One and four threads give identical results within box bounds",
          "[simulation][threading]") {
    flip::Simulation serial, parallel;
    constexpr float dt = 1.0f / 120;
    omp_set_dynamic(0);
    omp_set_num_threads(1);
    std::ranges::for_each(std::views::repeat(dt, 240), [&](float dt) { serial.step(dt); });
    omp_set_num_threads(4);
    std::ranges::for_each(std::views::repeat(dt, 240), [&](float dt) { parallel.step(dt); });
    REQUIRE(serial.particles.x == parallel.particles.x);
    REQUIRE(serial.particles.y == parallel.particles.y);
    REQUIRE(serial.particles.z == parallel.particles.z);
    REQUIRE(serial.particles.vx == parallel.particles.vx);
    REQUIRE(serial.particles.vy == parallel.particles.vy);
    REQUIRE(serial.particles.vz == parallel.particles.vz);
    for (const auto *axis : {&parallel.particles.x, &parallel.particles.y, &parallel.particles.z})
        REQUIRE(std::ranges::all_of(*axis, [](float value) {
            return std::isfinite(value) && value >= 0.01f && value <= 0.99f;
        }));
}

TEST_CASE("Reset restores particles and clears the grid", "[simulation]") {
    flip::Simulation simulation;
    const float y0 = simulation.particles.y[0];
    simulation.step(0.01f);
    simulation.grid.u.values[0] = 2;
    simulation.reset();
    REQUIRE(simulation.grid.u.values[0] == 0);
    REQUIRE(simulation.particles.y[0] == y0);
    REQUIRE(simulation.particles.vx.size() == simulation.particles.size());
}

TEST_CASE("Empty particle arrays can be stepped", "[simulation]") {
    flip::Simulation simulation;
    simulation.particles.resize(0);
    REQUIRE_NOTHROW(simulation.step(1.0f / 120));
}

TEST_CASE("Diagnostics measure particle speed and staggered grid divergence", "[diagnostics]") {
    flip::Simulation simulation;
    simulation.particles.resize(1);
    simulation.particles.vx[0] = 3;
    simulation.particles.vy[0] = 4;
    simulation.particles.vz[0] = 0;
    for (auto [i, j, k] : simulation.grid.u.cells())
        simulation.grid.u(i, j, k) = i * flip::MacGrid::spacing;
    const auto diagnostics = simulation.diagnostics();
    REQUIRE_THAT(diagnostics.max_speed, Catch::Matchers::WithinAbs(5, 1e-6));
    REQUIRE_THAT(diagnostics.max_abs_divergence, Catch::Matchers::WithinAbs(1, 1e-6));
    simulation.grid.u(1, 0, 0) = -1;
    REQUIRE(simulation.diagnostics().max_abs_divergence > 1);
    simulation.particles.resize(0);
    REQUIRE(simulation.diagnostics().max_speed == 0);
}

TEST_CASE("Parallel ranges visit every element once with uneven and empty chunks", "[threading]") {
    omp_set_dynamic(0);
    for (int workers : {1, 4}) {
        omp_set_num_threads(workers);
        for (std::size_t count : {0, 1, 43}) {
            std::vector<int> visits(count);
            flip::parallel_for_each(visits, [](int &visits) { ++visits; });
            REQUIRE(std::ranges::all_of(visits, [](int visits) { return visits == 1; }));
        }
    }
}

TEST_CASE("Cell traversal visits every coordinate in storage order", "[grid]") {
    flip::Field3D field(2, 3, 4);
    std::vector<std::size_t> indices;
    for (auto [i, j, k] : field.cells())
        indices.push_back(field.index(i, j, k));
    REQUIRE(std::ranges::equal(indices, std::views::iota(std::size_t{0}, field.values.size())));
}

TEST_CASE("Reset clears stage timings", "[diagnostics]") {
    flip::Simulation simulation;
    simulation.timings = {1, 2, 3};
    simulation.reset();
    REQUIRE(simulation.timings.gravity_ms == 0);
    REQUIRE(simulation.timings.advection_ms == 0);
    REQUIRE(simulation.timings.collisions_ms == 0);
    REQUIRE(simulation.diagnostics().max_abs_divergence == 0);
}
