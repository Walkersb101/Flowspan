#include "coupling/wind_water.hpp"

#include <catch2/catch_test_macros.hpp>
#include <cmath>

TEST_CASE("Coupled LBM air and FLIP water stay calm at hydrostatic rest",
          "[coupling][lbm][flip]") {
  constexpr float h = 0.05f;
  coupling::WindWaterOptions opts;
  opts.wind_accel_ms2 = {0.0, 0.0, 0.0};
  opts.lbm_substeps = 4;
  coupling::WindWaterSimulation sim(sim::Lattice3D(16, 10, 8, h), 0.008f, opts);
  sim.seed_water_block({0.0f, 0.0f, 0.0f}, {0.80f, 0.20f, 0.40f}, {32, 8, 16});

  const std::size_t initial_particles = sim.water().particles.size();
  for (int step = 0; step < 20; ++step) {
    sim.step();
    const auto d = sim.diagnostics();
    REQUIRE(d.water_particles == initial_particles);
    CHECK(d.max_water_speed_ms < 0.05f);
    CHECK(d.max_air_speed_ms < 0.05);
    CHECK(d.max_water_divergence < 5e-3f);
  }
}

TEST_CASE("Coupled LBM wind accelerates free-surface FLIP water stably",
          "[coupling][lbm][flip]") {
  constexpr float h = 0.05f;
  coupling::WindWaterOptions opts;
  opts.wind_accel_ms2 = {2.0, 0.0, 0.0};
  opts.lbm_substeps = 4;
  opts.drag_coefficient = 0.4f;
  coupling::WindWaterSimulation sim(sim::Lattice3D(16, 10, 8, h), 0.008f, opts);
  sim.seed_water_block({0.0f, 0.0f, 0.0f}, {0.80f, 0.20f, 0.40f}, {32, 8, 16});

  const std::size_t initial_particles = sim.water().particles.size();
  for (int step = 0; step < 30; ++step) {
    sim.step();
    const auto d = sim.diagnostics();
    REQUIRE(d.water_particles == initial_particles);
    CHECK(std::isfinite(d.max_water_speed_ms));
    CHECK(std::isfinite(d.max_air_speed_ms));
    CHECK(d.max_water_speed_ms < 4.0f);
    CHECK(d.max_air_speed_ms < 15.0);
    CHECK(d.max_water_divergence < 5e-3f);
  }

  const auto final_diag = sim.diagnostics();
  CHECK(final_diag.max_air_speed_ms > 0.2);
  CHECK(final_diag.mean_water_vx_ms > 1e-4);
}
