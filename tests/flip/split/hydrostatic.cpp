#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>

#include "flip/simulation.hpp"
#include "flip/split.hpp"

TEST_CASE("A resting pool transmits hydrostatic pressure without flow",
          "[split]") {
  constexpr int n = flip::MacGrid::resolution;
  constexpr int layers = 4;
  constexpr double h = flip::MacGrid::spacing;
  constexpr float dt = 0.005f;

  flip::Scenario pool;
  pool.origin = {0, 0, 0};
  pool.size = {1, layers * h, 1};
  pool.samples = {n, layers, n};
  pool.velocity = {0, 0, 0};
  flip::Simulation seed;
  seed.reset(pool);
  flip::SplitSimulation split;
  split.reset(seed.particles);
  split.step(dt);

  // With deposited-mass projection, the top wet/air face carries half the
  // interior face mass, placing p = 0 at the free surface y = layers * h.
  // The wet rows therefore carry 0.5*g*h, 1.5*g*h, ..., (layers - 0.5)*g*h.
  constexpr double impulse = dt * 9.81 * h * h * layers * layers / 2;
  REQUIRE(split.pressure_impulse() == Catch::Approx(impulse).epsilon(0.002));
  REQUIRE(std::abs(split.volume_flux()) < 1e-8);
  REQUIRE(split.flux_mismatch() < 1e-5);
  REQUIRE(split.max_divergence() < 1e-3);
}

TEST_CASE(
    "A resting pool with 2x2x2 markers per cell reports normalized "
    "hydrostatic impulse",
    "[split]") {
  constexpr int n = flip::MacGrid::resolution;
  constexpr int layers = 4;
  constexpr int markers_per_axis = 2;
  constexpr double h = flip::MacGrid::spacing;
  constexpr float dt = 0.005f;

  flip::Scenario pool;
  pool.origin = {0, 0, 0};
  pool.size = {1, layers * h, 1};
  pool.samples = {markers_per_axis * n, markers_per_axis * layers,
                  markers_per_axis * n};
  pool.velocity = {0, 0, 0};
  flip::Simulation seed;
  seed.reset(pool);
  flip::SplitSimulation split;
  split.reset(seed.particles);
  split.step(dt);

  constexpr double impulse = dt * 9.81 * h * h * layers * layers / 2;
  REQUIRE(split.pressure_impulse() == Catch::Approx(impulse).epsilon(0.01));
  REQUIRE(std::abs(split.volume_flux()) < 1e-7);
  REQUIRE(split.flux_mismatch() < 1e-5);
  REQUIRE(split.max_divergence() < 1e-3);
}

TEST_CASE("Split projection removes compression along z", "[split]") {
  flip::Scenario block;
  block.origin = {0.375f, 0.25f, 0.375f};
  block.size = {0.25f, 0.25f, 0.25f};
  block.samples = {8, 8, 8};
  block.velocity = {};
  flip::Simulation whole;
  whole.reset(block);
  auto &p = whole.particles;
  for (std::size_t i = 0; i < p.size(); ++i) p.vz[i] = 0.5f - p.z[i];
  flip::SplitSimulation split;
  split.reset(p);
  constexpr float dt = 1.0f / 240;
  split.step(dt);
  whole.step(dt);
  // Compare the contraction to an independent projection. A divergence
  // diagnostic that omits the z difference would also miss its own error.
  const auto contraction = [](const sim::Particles &particles) {
    double sum = 0;
    for (std::size_t i = 0; i < particles.size(); ++i)
      sum += (0.5 - particles.z[i]) * particles.vz[i];
    return sum;
  };
  REQUIRE(contraction(split.left()) + contraction(split.right()) ==
          Catch::Approx(contraction(p)).margin(1e-3));
}
