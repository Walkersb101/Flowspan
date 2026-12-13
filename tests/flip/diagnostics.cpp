#include "flip/simulation.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

TEST_CASE("Diagnostics measure particle speed and staggered grid divergence", "[diagnostics]") {
    flip::Simulation simulation;
    simulation.particles.resize(1);
    simulation.particles.vx[0] = 3;
    simulation.particles.vy[0] = 4;
    simulation.particles.vz[0] = 0;
    simulation.grid.cell_types[simulation.grid.pressure.index(0, 0, 0)] = flip::CellType::fluid;
    for (auto [i, j, k] : simulation.grid.velocity.u.cells())
        simulation.grid.velocity.u(i, j, k) = i * flip::MacGrid::spacing;
    simulation.grid.velocity.u(5, 5, 5) = -1;
    const auto diagnostics = simulation.diagnostics();
    REQUIRE_THAT(diagnostics.max_speed, Catch::Matchers::WithinAbs(5, 1e-6));
    REQUIRE_THAT(diagnostics.max_abs_divergence, Catch::Matchers::WithinAbs(1, 1e-6));
    simulation.grid.velocity.u(1, 0, 0) = -1;
    REQUIRE(simulation.diagnostics().max_abs_divergence > 1);
    simulation.particles.resize(0);
    REQUIRE(simulation.diagnostics().max_speed == 0);
}

TEST_CASE("Reset clears stage timings", "[diagnostics]") {
    flip::Simulation simulation;
    simulation.timings.gravity_ms = 1;
    simulation.timings.advection_ms = 2;
    simulation.timings.collisions_ms = 3;
    simulation.timings.particle_to_grid_ms = 4;
    simulation.timings.projection_ms = 5;
    simulation.timings.grid_to_particle_ms = 6;
    simulation.reset();
    REQUIRE(simulation.timings.gravity_ms == 0);
    REQUIRE(simulation.timings.advection_ms == 0);
    REQUIRE(simulation.timings.collisions_ms == 0);
    REQUIRE(simulation.timings.particle_to_grid_ms == 0);
    REQUIRE(simulation.timings.projection_ms == 0);
    REQUIRE(simulation.timings.grid_to_particle_ms == 0);
    REQUIRE(simulation.diagnostics().max_abs_divergence == 0);
}
