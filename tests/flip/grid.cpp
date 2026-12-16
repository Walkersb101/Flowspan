#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <limits>
#include <ranges>
#include <stdexcept>
#include <vector>

#include "flip/pressure.hpp"
#include "flip/simulation.hpp"

TEST_CASE("Fields use x-fastest indexing", "[grid]") {
  flip::Field3D field(2, 3, 4);
  REQUIRE(field.values.size() == 24);
  field(1, 2, 3) = 7;
  REQUIRE(field.values[23] == 7);
}

TEST_CASE("Fields reject invalid or oversized dimensions", "[grid]") {
  REQUIRE_THROWS_AS(flip::Field3D(0, 3, 4), std::invalid_argument);
  REQUIRE_THROWS_AS(flip::Field3D(std::numeric_limits<int>::max(),
                                  std::numeric_limits<int>::max(), 4),
                    std::length_error);
}

TEST_CASE("Transfer validates the last particle in a partial SIMD batch",
          "[grid]") {
  flip::Simulation simulation;
  auto &p = simulation.particles;
  p.resize(65);
  p.x.back() = p.y.back() = p.z.back() = 1;
  p.vx.back() = 3;
  simulation.transfer_particles_to_grid();
  constexpr int n = flip::MacGrid::resolution;
  REQUIRE(simulation.grid.velocity.u(n, n - 1, n - 1) == 3);
  p.vx.back() = std::numeric_limits<float>::infinity();
  REQUIRE_THROWS_AS(simulation.transfer_particles_to_grid(),
                    std::invalid_argument);
  p.vx.back() = 3;
  p.z.back() = std::numeric_limits<float>::quiet_NaN();
  REQUIRE_THROWS_AS(simulation.transfer_particles_to_grid(),
                    std::invalid_argument);
}

TEST_CASE("Cell traversal visits every coordinate in storage order", "[grid]") {
  flip::Field3D field(2, 3, 4);
  std::vector<std::size_t> indices;
  for (auto [i, j, k] : field.cells()) indices.push_back(field.index(i, j, k));
  REQUIRE(std::ranges::equal(
      indices, std::views::iota(std::size_t{0}, field.values.size())));
}

TEST_CASE(
    "Particle transfer classifies cells and normalizes staggered face "
    "velocities",
    "[grid]") {
  flip::Simulation simulation;
  auto &p = simulation.particles;
  auto &grid = simulation.grid;
  constexpr float h = flip::MacGrid::spacing;
  p.resize(3);
  p.x = {4.25f * h, 4.75f * h, 1.0f};
  p.y = {5.5f * h, 5.5f * h, 1.0f};
  p.z = {6.5f * h, 6.5f * h, 1.0f};
  p.vx = {2, 6, 7};
  p.vy = {4, 4, 8};
  p.vz = {-2, -2, 9};
  simulation.transfer_particles_to_grid();

  REQUIRE(std::ranges::count(grid.cell_types, flip::CellType::fluid) == 2);
  REQUIRE(grid.cell_types[grid.pressure.index(4, 5, 6)] ==
          flip::CellType::fluid);
  constexpr int last = flip::MacGrid::resolution - 1;
  REQUIRE(grid.cell_types[grid.pressure.index(last, last, last)] ==
          flip::CellType::fluid);
  REQUIRE(grid.velocity.u(4, 5, 6) == 3);
  REQUIRE(grid.velocity.u(5, 5, 6) == 5);
  REQUIRE(grid.weight.v(4, 5, 6) == 0.75f);
  REQUIRE(grid.weight.w(4, 5, 6) == 0.75f);
  REQUIRE(grid.velocity.v(4, 5, 6) == 4);
  REQUIRE(grid.velocity.w(4, 5, 6) == -2);
  REQUIRE(grid.weight.u(last + 1, last, last) == 1);
  REQUIRE(grid.velocity.u(last + 1, last, last) == 7);

  p.resize(0);
  simulation.transfer_particles_to_grid();
  REQUIRE(std::ranges::count(grid.cell_types, flip::CellType::fluid) == 0);
  REQUIRE(grid.weight.u(last + 1, last, last) == 0);
  REQUIRE(grid.velocity.u(last + 1, last, last) == 0);
}

TEST_CASE("Pressure projection removes fluid divergence and closes the walls",
          "[grid]") {
  flip::MacGrid grid;
  constexpr int n = flip::MacGrid::resolution;
  constexpr float h = flip::MacGrid::spacing;
  grid.cell_types[grid.pressure.index(0, 0, 0)] = flip::CellType::fluid;
  grid.cell_types[grid.pressure.index(1, 0, 0)] = flip::CellType::fluid;
  grid.velocity.u(1, 0, 0) = 1;
  grid.velocity.u(0, 0, 0) = grid.velocity.u(n, 1, 1) = 2;
  grid.velocity.v(0, 0, 0) = grid.velocity.v(1, n, 1) = 2;
  grid.velocity.w(0, 0, 0) = grid.velocity.w(1, 1, n) = 2;

  grid.project(1.0f / 120);

  REQUIRE(grid.velocity.u(0, 0, 0) == 0);
  REQUIRE(grid.velocity.u(n, 1, 1) == 0);
  REQUIRE(grid.velocity.v(0, 0, 0) == 0);
  REQUIRE(grid.velocity.v(1, n, 1) == 0);
  REQUIRE(grid.velocity.w(0, 0, 0) == 0);
  REQUIRE(grid.velocity.w(1, 1, n) == 0);
  REQUIRE(grid.pressure(0, 0, 0) != 0);
  for (int i : {0, 1}) {
    const float divergence =
        (grid.velocity.u(i + 1, 0, 0) - grid.velocity.u(i, 0, 0) +
         grid.velocity.v(i, 1, 0) - grid.velocity.v(i, 0, 0) +
         grid.velocity.w(i, 0, 1) - grid.velocity.w(i, 0, 0)) /
        h;
    REQUIRE_THAT(divergence, Catch::Matchers::WithinAbs(0, 1e-3));
    REQUIRE_THAT(grid.divergence(i, 0, 0),
                 Catch::Matchers::WithinAbs(divergence, 1e-6));
  }
}

TEST_CASE("Grid velocities extrapolate into nearby unweighted faces",
          "[grid]") {
  flip::Simulation simulation;
  auto &particles = simulation.particles;
  auto &grid = simulation.grid;
  constexpr float h = flip::MacGrid::spacing;
  particles.resize(1);
  particles.x[0] = particles.y[0] = particles.z[0] = 8.5f * h;
  particles.vx[0] = 2;
  particles.vy[0] = -3;
  particles.vz[0] = 4;
  simulation.transfer_particles_to_grid();
  REQUIRE(grid.weight.u(10, 8, 8) == 0);
  REQUIRE(grid.weight.v(8, 10, 8) == 0);
  REQUIRE(grid.weight.w(8, 8, 10) == 0);

  grid.extrapolate();

  REQUIRE(grid.velocity.u(9, 8, 8) == 2);
  REQUIRE(grid.velocity.v(8, 9, 8) == -3);
  REQUIRE(grid.velocity.w(8, 8, 9) == 4);
  REQUIRE(grid.velocity.u(10, 8, 8) == 2);
  REQUIRE(grid.velocity.v(8, 10, 8) == -3);
  REQUIRE(grid.velocity.w(8, 8, 10) == 4);
  REQUIRE(grid.velocity.u(9, 9, 9) == 2);

  // The second pass uses the same neighbors with the newly projected
  // velocities.
  grid.velocity.u(9, 8, 8) = 7;
  grid.extrapolate_from_stencils();
  REQUIRE(grid.velocity.u(9, 9, 9) == 7);

  // A new classification must discard the old surface.
  std::ranges::fill(grid.cell_types, flip::CellType::air);
  grid.velocity.u(9, 9, 9) = 0;
  grid.extrapolate();
  REQUIRE(grid.velocity.u(9, 9, 9) == 0);
}

TEST_CASE("Kinematic pressure has the same scale across projections",
          "[grid][projection]") {
  // A kinematic pressure of 8 m²/s² gives q = 4, 2, and 16 s⁻¹
  // for these timestep and spacing pairs.
  CHECK(flip::kinematic_pressure_from_scaled(4, 0.25f, 0.03125f) == 8);
  CHECK(flip::kinematic_pressure_from_scaled(2, 0.25f, 0.015625f) == 8);
  CHECK(flip::kinematic_pressure_from_scaled(16, 0.125f, 0.03125f) == 8);
}
