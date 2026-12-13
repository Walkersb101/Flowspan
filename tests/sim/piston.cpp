#include "sim/piston.hpp"

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <limits>
#include <stdexcept>

TEST_CASE("A one-axis piston follows the constant-force trajectory", "[piston]") {
    sim::Piston piston(2.5, 0.4, -0.6);
    constexpr double force = 3.75;
    constexpr double dt = 0.013;
    double max_position_error = 0;
    double max_velocity_error = 0;
    for (int step = 1; step <= 100; ++step) {
        piston.step(dt, force);
        const double t = step * dt;
        // Closed form evaluated from the initial conditions at absolute time.
        max_position_error = std::max(max_position_error,
            std::abs(piston.position_m() - (0.4 - 0.6 * t + 0.75 * t * t)));
        max_velocity_error = std::max(max_velocity_error,
            std::abs(piston.velocity_m_per_s() - (-0.6 + 1.5 * t)));
    }
    REQUIRE(max_position_error <= 1e-12);
    REQUIRE(max_velocity_error <= 1e-12);
    REQUIRE_THROWS_AS(sim::Piston(0), std::invalid_argument);
    REQUIRE_THROWS_AS(piston.step(0, force), std::invalid_argument);
    REQUIRE_THROWS_AS(piston.step(dt, std::numeric_limits<double>::infinity()),
                      std::invalid_argument);
}
