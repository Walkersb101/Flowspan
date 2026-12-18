#include "sph/solver.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <stdexcept>

TEST_CASE("SphSolver stays bounded and conserves energy ceiling over 80 steps",
          "[sph]") {
  sph::SphOptions opts;
  opts.particle_spacing_m = 0.04f;
  opts.sound_speed_ms = 18.0f;
  opts.viscosity_alpha = 0.2f;
  opts.cohesion_strength = 0.05f;
  opts.box_min = {0.0f, 0.0f, 0.0f};
  opts.box_max = {0.5f, 0.5f, 0.5f};

  sph::SphSolver solver(opts);
  solver.seed_block({0.06f, 0.06f, 0.06f}, {0.16f, 0.16f, 0.16f});
  REQUIRE(solver.particles.size() == 64);

  const auto init = solver.diagnostics();
  const double initial_energy = init.kinetic_energy_j + init.potential_energy_j;
  const float dt = solver.cfl_dt(0.35f);
  REQUIRE(dt > 0.0f);

  for (int s = 0; s < 80; ++s) {
    solver.step(dt);
  }
  const auto end = solver.diagnostics();
  CHECK(std::isfinite(end.max_speed_ms));
  CHECK(end.max_speed_ms < 5.0);
  CHECK(end.kinetic_energy_j + end.potential_energy_j <=
        initial_energy * 1.15 + 1.0e-4);
}

TEST_CASE("SphSolver zero-gravity rest droplet stays calm and cohesive",
          "[sph]") {
  sph::SphOptions opts;
  opts.particle_spacing_m = 0.04f;
  opts.gravity_ms2 = {0.0f, 0.0f, 0.0f};
  opts.cohesion_strength = 0.0f;
  sph::SphSolver solver(opts);
  solver.seed_block({0.2f, 0.2f, 0.2f}, {0.12f, 0.12f, 0.12f});
  const float dt = solver.cfl_dt(0.3f);
  for (int s = 0; s < 40; ++s) solver.step(dt);
  const auto d = solver.diagnostics();
  CHECK(d.max_speed_ms < 0.25);
}

TEST_CASE("SphSolver::extract_isolated separates lonely droplets for spray",
          "[sph]") {
  sph::SphOptions opts;
  opts.particle_spacing_m = 0.04f;
  opts.gravity_ms2 = {0.0f, 0.0f, 0.0f};
  sph::SphSolver solver(opts);
  // Coherent 3x3x3 cluster + 1 isolated fast droplet far away.
  solver.seed_block({0.1f, 0.1f, 0.1f}, {0.12f, 0.12f, 0.12f});
  const std::size_t cluster_n = solver.particles.size();
  solver.particles.resize(cluster_n + 1);
  solver.particles.x[cluster_n] = 0.85f;
  solver.particles.y[cluster_n] = 0.85f;
  solver.particles.z[cluster_n] = 0.85f;
  solver.particles.vx[cluster_n] = 3.0f;

  solver.step(solver.cfl_dt(0.3f));
  const auto spray = solver.extract_isolated(2, 1.0f);
  REQUIRE(spray.size() == 1);
  CHECK(solver.particles.size() == cluster_n);
  CHECK(spray.vx[0] == Catch::Approx(3.0f));
}

TEST_CASE("SphSolver rejects invalid options and timesteps", "[sph]") {
  sph::SphOptions bad;
  bad.particle_spacing_m = 0.0f;
  CHECK_THROWS_AS(sph::SphSolver(bad), std::invalid_argument);

  sph::SphSolver ok;
  CHECK_THROWS_AS(ok.step(0.0f), std::invalid_argument);
  CHECK_THROWS_AS(ok.step(-0.001f), std::invalid_argument);
  CHECK_THROWS_AS(ok.cfl_dt(0.0f), std::invalid_argument);
}
