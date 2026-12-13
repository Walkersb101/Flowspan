#include "flip/simulation.hpp"
#include "sim/piston.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>
#include <limits>
#include <stdexcept>

namespace {

constexpr double infinity = std::numeric_limits<double>::infinity();
constexpr double nan_double = std::numeric_limits<double>::quiet_NaN();
constexpr double max_double = std::numeric_limits<double>::max();
constexpr double min_double = std::numeric_limits<double>::min();
constexpr float max_float = std::numeric_limits<float>::max();

struct Chamber {
    explicit Chamber(sim::Lattice3D cells = {1, 1, 1})
        : velocity(cells), pressure(cells), divergence(cells) {}

    sim::StaggeredFaces velocity;
    sim::Field3D pressure, divergence;
    flip::PistonBoundary boundary{0, 0, 1, 0};

    flip::PistonProjectionResult project(double dt = 1) {
        return flip::project_piston_chamber(dt, boundary, velocity, pressure, divergence);
    }
};

} // namespace

TEST_CASE("Piston projection rejects invalid boundary inputs", "[limits][piston][projection]") {
    Chamber chamber;
    for (double invalid : {0.0, -1.0, infinity, nan_double}) {
        CAPTURE(invalid);
        CHECK_THROWS_AS(chamber.project(invalid), std::invalid_argument);
        chamber.boundary.density_kg_per_m3 = invalid;
        CHECK_THROWS_AS(chamber.project(), std::invalid_argument);
        chamber.boundary.density_kg_per_m3 = 1;
    }
    for (double outlet : {0.0, -1.0, infinity, nan_double}) {
        CAPTURE(outlet);
        chamber.boundary.outlet_position_m = outlet;
        CHECK_THROWS_AS(chamber.project(), std::invalid_argument);
    }
    chamber.boundary.outlet_position_m = 1;
    for (double invalid : {-2.0 * max_float, 2.0 * max_float, infinity, nan_double}) {
        CAPTURE(invalid);
        chamber.boundary.velocity_m_per_s = invalid;
        CHECK_THROWS_AS(chamber.project(), std::invalid_argument);
        chamber.boundary.velocity_m_per_s = 0;
        chamber.boundary.outlet_pressure_pa = invalid;
        CHECK_THROWS_AS(chamber.project(), std::invalid_argument);
        chamber.boundary.outlet_pressure_pa = 0;
    }
}

TEST_CASE("Piston projection rejects incompatible MAC storage", "[limits][piston][projection]") {
    Chamber chamber;
    SECTION("pressure aliases divergence") {
        CHECK_THROWS_AS(flip::project_piston_chamber(1, chamber.boundary, chamber.velocity,
                                                    chamber.pressure, chamber.pressure),
                        std::invalid_argument);
    }
    SECTION("divergence has a different shape") {
        sim::Field3D divergence(1, 2, 1);
        CHECK_THROWS_AS(flip::project_piston_chamber(1, chamber.boundary, chamber.velocity,
                                                    chamber.pressure, divergence),
                        std::invalid_argument);
    }
    SECTION("a face array is short") {
        chamber.velocity.u.values.pop_back();
        CHECK_THROWS_AS(chamber.project(), std::invalid_argument);
    }
    SECTION("pressure storage is short") {
        chamber.pressure.values.clear();
        CHECK_THROWS_AS(chamber.project(), std::invalid_argument);
    }
}

TEST_CASE("Piston projection rejects unrepresentable scales", "[limits][piston][projection]") {
    Chamber chamber;
    using Catch::Matchers::Message;
    constexpr auto message = "Piston chamber scales are outside the solver range";
    for (double length : {1e-154, max_double}) {
        CAPTURE(length);
        chamber.boundary.outlet_position_m = length;
        CHECK_THROWS_MATCHES(chamber.project(), std::invalid_argument, Message(message));
    }
    chamber.boundary.outlet_position_m = 1;
    chamber.boundary.density_kg_per_m3 = max_double;
    CHECK_THROWS_MATCHES(chamber.project(min_double), std::invalid_argument, Message(message));
    chamber.boundary.density_kg_per_m3 = min_double;
    CHECK_THROWS_MATCHES(chamber.project(max_double), std::invalid_argument, Message(message));
}

TEST_CASE("Piston projection checks the RHS and conjugate gradient arithmetic",
          "[limits][piston][projection]") {
    using Catch::Matchers::Message;
    SECTION("finite input overflows the squared RHS norm") {
        Chamber chamber;
        chamber.velocity.u(1, 0, 0) = 1;
        CHECK_THROWS_MATCHES(chamber.project(1e-160), std::invalid_argument,
                             Message("Nonfinite chamber pressure RHS"));
    }
    SECTION("the curvature overflows while the squared RHS norm stays finite") {
        Chamber chamber;
        chamber.boundary.outlet_position_m = 1e-100;
        chamber.velocity.u(1, 0, 0) = 1;
        CHECK_THROWS_MATCHES(chamber.project(), std::runtime_error,
                             Message("Invalid piston chamber pressure iteration"));
    }
    SECTION("finite positive curvature gives an unrepresentable CG step") {
        Chamber chamber({4, 1, 1});
        chamber.boundary.outlet_position_m = 4e154;
        // The unit RHS is uniform. Only the outlet contributes to the
        // curvature, so the first CG step length is about 2e308.
        for (int i = 1; i <= 4; ++i)
            chamber.velocity.u(i, 0, 0) = static_cast<float>(i);
        CHECK_THROWS_MATCHES(chamber.project(1e-154), std::runtime_error,
                             Message("Nonfinite piston chamber pressure residual"));
    }
    SECTION("the iteration limit is reached before an inlet disturbance reaches the outlet") {
        Chamber chamber({4097, 1, 1});
        chamber.boundary.outlet_position_m = 4097;
        chamber.boundary.velocity_m_per_s = 1;
        // The tridiagonal operator extends the Krylov subspace by at most
        // one cell per iteration, and the solver caps the count at 4096.
        CHECK_THROWS_MATCHES(chamber.project(), std::runtime_error,
                             Message("Piston chamber pressure solve did not converge"));
    }
}

TEST_CASE("Uniform piston flow accepts finite values at the field limits",
          "[limits][piston][projection]") {
    Chamber chamber({1, 1, 1, max_float});
    chamber.boundary = {0, max_float, 1, -max_float, max_double};
    chamber.velocity.u(1, 0, 0) = max_float;

    const auto result = chamber.project(max_double);

    CHECK(chamber.velocity.u(0, 0, 0) == max_float);
    CHECK(chamber.velocity.u(1, 0, 0) == max_float);
    CHECK(chamber.pressure(0, 0, 0) == -max_float);
    CHECK(chamber.divergence(0, 0, 0) == 0);
    CHECK(result.force_x_newtons == double(max_float) * (double(max_float) * max_float));
    CHECK(result.relative_volume_flux_m3_per_s == 0);
    CHECK(result.max_relative_normal_speed_m_per_s == 0);
}

TEST_CASE("Fields reject invalid geometry before allocating", "[limits][grid]") {
    constexpr float inf = std::numeric_limits<float>::infinity();
    constexpr float quiet_nan = std::numeric_limits<float>::quiet_NaN();
    for (float spacing : {0.0f, -1.0f, inf, quiet_nan}) {
        CAPTURE(spacing);
        CHECK_THROWS_AS(sim::Field3D(sim::Lattice3D(1, 1, 1, spacing)), std::invalid_argument);
    }
    CHECK_THROWS_AS(sim::Field3D(sim::Lattice3D(1, 1, 1, 1, {0, inf, 0})),
                    std::invalid_argument);
    CHECK_THROWS_AS(sim::Field3D(sim::Lattice3D(1, 1, 1, 1, {0, 0, quiet_nan})),
                    std::invalid_argument);

    constexpr int max_extent = std::numeric_limits<int>::max();
    CHECK_THROWS_AS(sim::Lattice3D(max_extent, max_extent, max_extent), std::length_error);
    // The first face lattice must reject nx + 1 before allocating any faces.
    const sim::Lattice3D cells(max_extent, 1, 1);
    CHECK_THROWS_AS(sim::StaggeredFaces{cells}, std::length_error);
}

TEST_CASE("Piston rejects nonfinite state and preserves state on overflow", "[limits][piston]") {
    CHECK_THROWS_AS(sim::Piston(-1), std::invalid_argument);
    CHECK_THROWS_AS(sim::Piston(infinity), std::invalid_argument);
    CHECK_THROWS_AS(sim::Piston(1, nan_double), std::invalid_argument);
    CHECK_THROWS_AS(sim::Piston(1, 0, infinity), std::invalid_argument);

    sim::Piston piston(1, 2, 3);
    CHECK_THROWS_AS(piston.step(infinity, 0), std::invalid_argument);
    CHECK_THROWS_AS(piston.step(1, nan_double), std::invalid_argument);
    CHECK_THROWS_AS(piston.step(max_double, 0), std::overflow_error);
    CHECK_THROWS_AS(piston.step(2, max_double), std::overflow_error);
    CHECK(piston.position_m() == 2);
    CHECK(piston.velocity_m_per_s() == 3);

    sim::Piston stationary(max_double, -max_double);
    stationary.step(max_double, 0);
    CHECK(stationary.position_m() == -max_double);
    CHECK(stationary.velocity_m_per_s() == 0);
}

TEST_CASE("Free surface projection rejects invalid timesteps before updating fields",
          "[limits][projection]") {
    flip::MacGrid grid;
    grid.velocity.u(0, 0, 0) = 1;
    for (float dt : {0.0f, -1.0f, std::numeric_limits<float>::infinity(),
                     std::numeric_limits<float>::quiet_NaN()}) {
        CAPTURE(dt);
        CHECK_THROWS_AS(grid.project(dt), std::invalid_argument);
        CHECK(grid.velocity.u(0, 0, 0) == 1);
    }
}

TEST_CASE("Simulation validates limits and confines particles at both box walls",
          "[limits][simulation]") {
    flip::Simulation simulation;
    auto block = simulation.scenario();
    block.samples = {flip::Scenario::max_samples, 1, 1};
    simulation.reset(block);
    REQUIRE(simulation.particles.size() == flip::Scenario::max_samples);
    ++block.samples[0];
    CHECK_THROWS_AS(simulation.reset(block), std::invalid_argument);

    for (float ratio : {-1.0f, 2.0f, std::numeric_limits<float>::quiet_NaN()}) {
        CAPTURE(ratio);
        simulation.flip_ratio = ratio;
        CHECK_THROWS_AS(simulation.step(0.01f), std::invalid_argument);
    }

    simulation.flip_ratio = 1;
    auto &particles = simulation.particles;
    particles.resize(2);
    particles.x = {0, 1};
    particles.y = particles.z = {0.5f, 0.5f};
    particles.vx = {-1, 1};
    particles.vy = particles.vz = {0, 0};
    simulation.step(0.01f);
    CHECK(particles.x[0] == 0.01f);
    CHECK(particles.x[1] == 0.99f);
    CHECK(particles.vx[0] > 0);
    CHECK(particles.vx[1] < 0);
}
