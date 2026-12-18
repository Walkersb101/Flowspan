#include "flip/simulation.hpp"

#include <omp.h>

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <limits>
#include <ranges>
#include <stdexcept>

TEST_CASE("Simulation seeds particles and a staggered grid", "[simulation]") {
  flip::Simulation simulation;
  REQUIRE(simulation.particles.size() == 32768);
  REQUIRE(simulation.grid.velocity.u.lattice.nx == 33);
  REQUIRE(simulation.grid.velocity.v.lattice.ny == 33);
  REQUIRE(simulation.grid.velocity.w.lattice.nz == 33);
}

TEST_CASE("Steps reject invalid time steps and mismatched arrays",
          "[simulation]") {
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
  simulation.particles.resize(1);
  constexpr float position = 16.5f * flip::MacGrid::spacing;
  simulation.particles.x[0] = position;
  simulation.particles.y[0] = position;
  simulation.particles.z[0] = position;
  constexpr float dt = 1.0f / 120;
  const float y0 = simulation.particles.y[0];
  simulation.step(dt);
  REQUIRE_THAT(simulation.particles.vy[0],
               Catch::Matchers::WithinAbs(-9.81f * dt, 1e-6));
  // RK4 samples the grid velocity at sub-step positions, which approaches the
  // zero-velocity air face below an isolated marker.
  REQUIRE_THAT(simulation.particles.y[0],
               Catch::Matchers::WithinAbs(y0 - 9.81f * dt * dt, 2e-5));
}

TEST_CASE("Configured gravity controls free fall and the CFL estimate",
          "[simulation][flip]") {
  flip::Simulation simulation(8);
  const float h = simulation.grid.cells.spacing;
  const float center = 4.5f * h;
  simulation.reset({{4 * h, 4 * h, 4 * h}, {h, h, h}, {}, {1, 1, 1}});
  constexpr float dt = 0.01f;
  simulation.gravity = {0.0f, 0.0f, 0.0f};
  CHECK(std::isinf(simulation.cfl_dt()));
  simulation.step(dt);
  CHECK(simulation.particles.x[0] == center);
  CHECK(simulation.particles.y[0] == center);
  CHECK(simulation.particles.z[0] == center);
  CHECK(simulation.diagnostics().max_speed == 0.0f);

  simulation.gravity = {1.0f, -2.0f, 2.0f};
  CHECK_THAT(simulation.cfl_dt(),
             Catch::Matchers::WithinAbs(0.8f * h / std::sqrt(3.0f * h), 1e-6));
  simulation.step(dt);
  CHECK_THAT(simulation.particles.vx[0], Catch::Matchers::WithinAbs(dt, 1e-6));
  CHECK_THAT(simulation.particles.vy[0],
             Catch::Matchers::WithinAbs(-2 * dt, 1e-6));
  CHECK_THAT(simulation.particles.vz[0],
             Catch::Matchers::WithinAbs(2 * dt, 1e-6));
}

TEST_CASE("RK4 grid advection preserves circular streamlines", "[simulation]") {
  flip::Simulation simulation;
  const float h = simulation.grid.cells.spacing;
  for (auto [i, j, k] : simulation.grid.velocity.u.cells()) {
    const float y = (j + 0.5f) * h;
    simulation.grid.velocity.u(i, j, k) = -(y - 0.5f);
  }
  for (auto [i, j, k] : simulation.grid.velocity.v.cells()) {
    const float x = (i + 0.5f) * h;
    simulation.grid.velocity.v(i, j, k) = x - 0.5f;
  }
  simulation.particles.resize(1);
  simulation.particles.x[0] = 0.7f;
  simulation.particles.y[0] = 0.5f;
  simulation.particles.z[0] = 0.5f;

  // One quarter revolution (pi/2 radians) in 16 steps of an angular-velocity-1
  // rigid rotation; forward Euler drifts outward by > 1e-2, while RK4 stays on
  // the exact radius 0.2.
  constexpr int steps = 16;
  constexpr float dt = 1.57079632679f / steps;
  for (int step = 0; step < steps; ++step) simulation.advect_particles(dt);
  const float dx = simulation.particles.x[0] - 0.5f;
  const float dy = simulation.particles.y[0] - 0.5f;
  const float radius = std::sqrt(dx * dx + dy * dy);
  CHECK_THAT(radius, Catch::Matchers::WithinAbs(0.2f, 1e-5));
  CHECK_THAT(simulation.particles.x[0], Catch::Matchers::WithinAbs(0.5f, 1e-4));
  CHECK_THAT(simulation.particles.y[0], Catch::Matchers::WithinAbs(0.7f, 1e-4));
}

TEST_CASE("One and four threads give identical results within box bounds",
          "[simulation][threading]") {
  flip::Simulation serial, parallel;
  constexpr float dt = 1.0f / 120;
  omp_set_dynamic(0);
  omp_set_num_threads(1);
  std::ranges::for_each(std::views::repeat(dt, 5),
                        [&](float dt) { serial.step(dt); });
  omp_set_num_threads(4);
  std::ranges::for_each(std::views::repeat(dt, 5),
                        [&](float dt) { parallel.step(dt); });
  REQUIRE(serial.particles.x == parallel.particles.x);
  REQUIRE(serial.particles.y == parallel.particles.y);
  REQUIRE(serial.particles.z == parallel.particles.z);
  REQUIRE(serial.particles.vx == parallel.particles.vx);
  REQUIRE(serial.particles.vy == parallel.particles.vy);
  REQUIRE(serial.particles.vz == parallel.particles.vz);
  REQUIRE(serial.grid.cell_types == parallel.grid.cell_types);
  REQUIRE(serial.grid.velocity.u.values == parallel.grid.velocity.u.values);
  REQUIRE(serial.grid.velocity.v.values == parallel.grid.velocity.v.values);
  REQUIRE(serial.grid.velocity.w.values == parallel.grid.velocity.w.values);
  REQUIRE(serial.grid.pressure.values == parallel.grid.pressure.values);
  REQUIRE(serial.grid.divergence.values == parallel.grid.divergence.values);
  REQUIRE(serial.grid.weight.u.values == parallel.grid.weight.u.values);
  REQUIRE(serial.grid.weight.v.values == parallel.grid.weight.v.values);
  REQUIRE(serial.grid.weight.w.values == parallel.grid.weight.w.values);
  for (const auto *axis :
       {&parallel.particles.x, &parallel.particles.y, &parallel.particles.z})
    REQUIRE(std::ranges::all_of(*axis, [](float value) {
      return std::isfinite(value) && value >= 0.01f && value <= 0.99f;
    }));
}

TEST_CASE("Reset restores particles and clears the grid", "[simulation]") {
  flip::Simulation simulation;
  const float y0 = simulation.particles.y[0];
  simulation.step(0.01f);
  simulation.grid.velocity.u.values[0] = 2;
  simulation.reset();
  REQUIRE(simulation.grid.velocity.u.values[0] == 0);
  REQUIRE(simulation.particles.y[0] == y0);
  REQUIRE(simulation.particles.vx.size() == simulation.particles.size());
}

TEST_CASE("Empty particle arrays can be stepped", "[simulation]") {
  flip::Simulation simulation;
  simulation.particles.resize(0);
  REQUIRE_NOTHROW(simulation.step(1.0f / 120));
}

TEST_CASE("Simulation projects the velocity created by converging particles",
          "[simulation]") {
  flip::Simulation simulation;
  auto &particles = simulation.particles;
  constexpr float h = flip::MacGrid::spacing;
  particles.resize(2);
  particles.x = {8.5f * h, 9.5f * h};
  particles.y = {8.5f * h, 8.5f * h};
  particles.z = {8.5f * h, 8.5f * h};
  particles.vx = {1, -1};
  simulation.transfer_particles_to_grid();
  REQUIRE_THAT(simulation.diagnostics().max_abs_divergence,
               Catch::Matchers::WithinAbs(1 / h, 1e-6));

  simulation.step(1.0f / 120);

  REQUIRE_THAT(simulation.diagnostics().max_abs_divergence,
               Catch::Matchers::WithinAbs(0, 1e-3));
}

TEST_CASE("Grid transfer blends PIC velocities with FLIP increments",
          "[simulation]") {
  flip::Simulation simulation;
  auto &particles = simulation.particles;
  auto &grid = simulation.grid;
  constexpr float h = flip::MacGrid::spacing;
  particles.resize(1);
  particles.x[0] = particles.y[0] = particles.z[0] = 8.5f * h;
  particles.vx[0] = 8;
  simulation.transfer_particles_to_grid();
  std::ranges::fill(grid.velocity.u.values, 3);
  std::ranges::fill(grid.previous.u.values, 2);

  SECTION("PIC replaces the particle velocity") {
    simulation.transfer_grid_to_particles(0);
    REQUIRE(particles.vx[0] == 3);
  }
  SECTION("FLIP adds the change in grid velocity") {
    simulation.transfer_grid_to_particles(1);
    REQUIRE(particles.vx[0] == 9);
  }
  SECTION("A mixed transfer interpolates between PIC and FLIP") {
    simulation.transfer_grid_to_particles(0.25f);
    REQUIRE(particles.vx[0] == 4.5f);
  }
}

TEST_CASE("Custom blocks retain their starting conditions across resets",
          "[simulation]") {
  flip::Simulation simulation;
  flip::Scenario block;
  block.origin = {0, 0.25f, 0.5f};
  block.size = {1, 0.5f, 0.5f};
  block.samples = {2, 1, 4};
  block.velocity = {1, -2, 3};
  simulation.reset(block);
  const auto &p = simulation.particles;
  REQUIRE(p.size() == 8);
  REQUIRE(p.x.front() == 0.25f);
  REQUIRE(p.x.back() == 0.75f);
  REQUIRE(p.y.front() == 0.5f);
  REQUIRE(p.z.back() == 0.9375f);
  simulation.step(1.f / 120);
  simulation.reset();
  REQUIRE(p.vy.back() == -2);
  REQUIRE(p.z.back() == 0.9375f);
  block.samples[0] = 0;
  REQUIRE_THROWS_AS(simulation.reset(block), std::invalid_argument);
  block.samples[0] = 2;
  block.origin[0] = 0.1f;
  REQUIRE_THROWS_AS(simulation.reset(block), std::invalid_argument);
  REQUIRE(simulation.scenario().count() == 8);
}

TEST_CASE("Simulation supports runtime-configurable grid resolutions",
          "[simulation]") {
  REQUIRE_THROWS_AS(flip::MacGrid(6), std::invalid_argument);
  REQUIRE_THROWS_AS(flip::MacGrid(9), std::invalid_argument);
  REQUIRE_THROWS_AS(flip::Simulation(6), std::invalid_argument);
  REQUIRE_THROWS_AS(flip::Simulation(15), std::invalid_argument);

  for (int resolution : {16, 24}) {
    CAPTURE(resolution);
    flip::Simulation simulation(resolution);
    const float h = 1.0f / resolution;
    REQUIRE(simulation.grid.cells.nx == resolution);
    REQUIRE(simulation.grid.cells.ny == resolution);
    REQUIRE(simulation.grid.cells.nz == resolution);
    REQUIRE(simulation.grid.cells.spacing == h);
    REQUIRE(simulation.grid.velocity.u.lattice.nx == resolution + 1);
    REQUIRE(simulation.grid.velocity.v.lattice.ny == resolution + 1);
    REQUIRE(simulation.grid.velocity.w.lattice.nz == resolution + 1);

    auto &particles = simulation.particles;
    particles.resize(2);
    particles.x = {4.5f * h, 5.5f * h};
    particles.y = {4.5f * h, 4.5f * h};
    particles.z = {4.5f * h, 4.5f * h};
    particles.vx = {1, -1};
    particles.vy = {0, 0};
    particles.vz = {0, 0};
    simulation.transfer_particles_to_grid();
    REQUIRE_THAT(simulation.diagnostics().max_abs_divergence,
                 Catch::Matchers::WithinAbs(1.0f / h, 1e-5));

    simulation.step(1.0f / 120);
    REQUIRE_THAT(simulation.diagnostics().max_abs_divergence,
                 Catch::Matchers::WithinAbs(0, 1e-3));
  }
}
