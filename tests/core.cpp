#include "flip/simulation.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <limits>
#include <omp.h>
#include <stdexcept>

TEST_CASE("Fields use x-fastest indexing", "[grid]") {
    flip::Field3D field(2, 3, 4);
    REQUIRE(field.values.size() == 24);
    field(1, 2, 3) = 7;
    REQUIRE(field.values[23] == 7);
}

TEST_CASE("Fields reject invalid or oversized dimensions", "[grid]") {
    REQUIRE_THROWS_AS(flip::Field3D(0, 3, 4), std::invalid_argument);
    REQUIRE_THROWS_AS(flip::Field3D(std::numeric_limits<int>::max(),
                                  std::numeric_limits<int>::max(), 4), std::length_error);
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
    REQUIRE_THROWS_AS(simulation.step(std::numeric_limits<float>::quiet_NaN()), std::invalid_argument);
    REQUIRE_THROWS_AS(simulation.step(std::numeric_limits<float>::infinity()), std::invalid_argument);
    simulation.particles.vx.pop_back();
    REQUIRE_THROWS_AS(simulation.step(0.01f), std::invalid_argument);
}

TEST_CASE("Gravity updates velocity before advection", "[simulation]") {
    flip::Simulation simulation;
    constexpr float dt = 1.0f / 120;
    const float y0 = simulation.particles.y[0];
    simulation.step(dt);
    REQUIRE_THAT(simulation.particles.vy[0], Catch::Matchers::WithinAbs(-9.81f * dt, 1e-6));
    REQUIRE_THAT(simulation.particles.y[0], Catch::Matchers::WithinAbs(y0 - 9.81f * dt * dt, 1e-6));
}

TEST_CASE("One and four threads give identical results within box bounds", "[simulation][threading]") {
    flip::Simulation serial, parallel;
    constexpr float dt = 1.0f / 120;
    omp_set_dynamic(0);
    omp_set_num_threads(1);
    for (int i = 0; i < 240; ++i) serial.step(dt);
    omp_set_num_threads(4);
    for (int i = 0; i < 240; ++i) parallel.step(dt);
    REQUIRE(serial.particles.x == parallel.particles.x);
    REQUIRE(serial.particles.y == parallel.particles.y);
    REQUIRE(serial.particles.z == parallel.particles.z);
    REQUIRE(serial.particles.vx == parallel.particles.vx);
    REQUIRE(serial.particles.vy == parallel.particles.vy);
    REQUIRE(serial.particles.vz == parallel.particles.vz);
    for (const auto* axis : {&parallel.particles.x, &parallel.particles.y, &parallel.particles.z})
        for (float value : *axis) {
            REQUIRE(std::isfinite(value));
            REQUIRE(value >= 0.01f);
            REQUIRE(value <= 0.99f);
        }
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
