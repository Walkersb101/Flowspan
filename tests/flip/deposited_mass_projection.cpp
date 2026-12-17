#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <ranges>

#include "flip/simulation.hpp"

TEST_CASE(
    "The deposited-mass projection preserves flux with unequal face masses",
    "[projection][reference]") {
  flip::MacGrid grid;
  grid.cell_types[0] = flip::CellType::fluid;
  grid.velocity.u(1, 0, 0) = 1;
  grid.weight.u(1, 0, 0) = 1;
  grid.weight.v(0, 1, 0) = 2;
  grid.weight.w(0, 0, 1) = 4;

  grid.project(1.0f / 240);
  // The three free faces carry flux updates in the ratio 1 : 1/2 : 1/4.
  CHECK(grid.velocity.u(1, 0, 0) == Catch::Approx(3. / 7));
  CHECK(grid.velocity.v(0, 1, 0) == Catch::Approx(-2. / 7));
  CHECK(grid.velocity.w(0, 0, 1) == Catch::Approx(-1. / 7));
  CHECK(grid.divergence(0, 0, 0) == Catch::Approx(0).margin(1e-5));
}

TEST_CASE("The reference projection keeps a hydrostatic pool at rest",
          "[projection][reference]") {
  flip::Simulation sim;
  flip::Scenario pool;
  pool.origin = {0, 0, 0};
  pool.size = {1, 0.25f, 1};
  pool.samples = {64, 16, 64};
  pool.velocity = {};
  sim.reset(pool);

  for (int step = 0; step < 4; ++step) sim.step(1.0f / 9600);
  const auto result = sim.diagnostics();
  CHECK(result.max_abs_divergence < 5e-5f);
  CHECK(result.max_speed < 1e-5f);
}

TEST_CASE("Deposited-mass projection does not amplify frozen marker energy",
          "[projection][reference]") {
  flip::Simulation sim;
  // A sparse free surface with uneven face support. Uniform projection
  // increases marker energy by 2.2% in this force-free configuration.
  sim.particles.clear();
  sim.particles.x = {0.53f, 0.53f, 0.50f, 0.51f};
  sim.particles.y = {0.54f, 0.52f, 0.50f, 0.47f};
  sim.particles.z = {0.50f, 0.48f, 0.54f, 0.54f};
  sim.particles.vx = {-1, 1, 0, 1};
  sim.particles.vy = {1, 1, 0, 0};
  sim.particles.vz = {-1, 1, -1, -1};
  const auto energy = [&] {
    double sum = 0;
    for (const auto [u, v, w] :
         std::views::zip(sim.particles.vx, sim.particles.vy, sim.particles.vz))
      sum += 0.5 * (double(u) * u + double(v) * v + double(w) * w);
    return sum;
  };

  const double initial = energy();
  sim.transfer_particles_to_grid();
  sim.grid.previous.u.values = sim.grid.velocity.u.values;
  sim.grid.previous.v.values = sim.grid.velocity.v.values;
  sim.grid.previous.w.values = sim.grid.velocity.w.values;
  sim.grid.project(1.0f / 240);
  sim.transfer_grid_to_particles(1);
  CHECK(energy() <= initial);
  CHECK(sim.diagnostics().max_abs_divergence < 1e-4f);
}

TEST_CASE(
    "Ghost-fluid free-surface projection improves non-cell-aligned hydrostatic "
    "pressure",
    "[projection][reference]") {
  constexpr float h = flip::MacGrid::spacing;
  constexpr float H = 0.265f;  // 8.48 * h (non-cell-aligned on 32^3)
  constexpr float dt = 1.0f / 240;
  constexpr double g = 9.81;

  flip::Scenario pool;
  pool.origin = {0, 0, 0};
  pool.size = {1, H, 1};
  pool.samples = {64, 17, 64};
  pool.velocity = {};

  flip::Simulation ghost_sim;
  ghost_sim.reset(pool);
  ghost_sim.step(dt);

  // Compare against staircase p = 0 (phi cleared so theta = 1 everywhere).
  flip::Simulation staircase_sim;
  staircase_sim.reset(pool);
  staircase_sim.transfer_particles_to_grid();
  staircase_sim.grid.enforce_walls();
  for (int k = 0; k < flip::MacGrid::resolution; ++k)
    for (int j = 1; j < flip::MacGrid::resolution; ++j)
      for (int i = 0; i < flip::MacGrid::resolution; ++i) {
        const auto cell = staircase_sim.grid.pressure.index(i, j, k);
        if (staircase_sim.grid.cell_types[cell] == flip::CellType::fluid ||
            staircase_sim.grid.cell_types[cell - flip::MacGrid::resolution] ==
                flip::CellType::fluid)
          staircase_sim.grid.velocity.v(i, j, k) -= 9.81f * dt;
      }
  std::ranges::fill(staircase_sim.grid.phi.values, 3.0f * h);
  staircase_sim.grid.project(dt);

  double ghost_max_error = 0;
  double staircase_max_error = 0;
  const int cx = flip::MacGrid::resolution / 2;
  const int cz = flip::MacGrid::resolution / 2;
  for (int j = 0; j < flip::MacGrid::resolution; ++j) {
    const auto cell = ghost_sim.grid.pressure.index(cx, j, cz);
    if (ghost_sim.grid.cell_types[cell] != flip::CellType::fluid) continue;
    const double y = (j + 0.5) * h;
    const double analytical = std::max(0.0, g * (double(H) - y));
    ghost_max_error = std::max(
        ghost_max_error,
        std::abs(double(ghost_sim.grid.pressure(cx, j, cz)) - analytical));
    staircase_max_error = std::max(
        staircase_max_error,
        std::abs(double(staircase_sim.grid.pressure(cx, j, cz)) - analytical));
  }
  CHECK(ghost_max_error < staircase_max_error);
  CHECK(ghost_max_error < 0.15);
  CHECK(ghost_sim.grid.pressure(cx, 8, cz) <
        staircase_sim.grid.pressure(cx, 8, cz));
}
