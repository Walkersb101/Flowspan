#include "flip/multirate.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include "flip/timestep_blend.hpp"

namespace {

flip::Particles pool(float velocity) {
  flip::Scenario scenario;
  scenario.origin = {0, 0, 0};
  scenario.size = {1, 0.125f, 1};
  scenario.samples = {32, 4, 32};
  scenario.velocity = {velocity, 0, 0};
  flip::Simulation seed;
  seed.reset(scenario);
  return seed.particles;
}

flip::Particles full_box_vortex(bool asymmetric, int resolution = 32) {
  flip::Scenario scenario;
  scenario.origin = {0, 0, 0};
  scenario.size = {1, 1, 1};
  scenario.samples = {resolution, resolution, resolution};
  flip::Simulation seed(resolution);
  seed.reset(scenario);
  auto particles = seed.particles;
  for (std::size_t i = 0; i < particles.size(); ++i) {
    const double x = particles.x[i], y = particles.y[i], z = particles.z[i];
    double vx =
        0.3 * std::sin(std::numbers::pi * x) * std::cos(std::numbers::pi * y);
    if (asymmetric)
      vx += 0.2 * std::sin(std::numbers::pi * x) +
            0.08 * std::sin(2 * std::numbers::pi * x) *
                std::cos(std::numbers::pi * z);
    particles.vx[i] = static_cast<float>(vx);
    particles.vy[i] = static_cast<float>(-0.3 * std::cos(std::numbers::pi * x) *
                                         std::sin(std::numbers::pi * y));
    particles.vz[i] = 0;
  }
  // Seed two seam-adjacent markers in opposite vortex jets so a short window
  // exercises crossings in both directions without evacuating any cell.
  const auto extra = particles.size();
  particles.resize(extra + 2);
  particles.x[extra] = 0.4995f;
  particles.y[extra] = 0.1f;
  particles.z[extra] = 0.5f;
  particles.vx[extra] = 0.3f;
  particles.vy[extra] = 0;
  particles.vz[extra] = 0;
  particles.x[extra + 1] = 0.5005f;
  particles.y[extra + 1] = 0.9f;
  particles.z[extra + 1] = 0.5f;
  particles.vx[extra + 1] = -0.3f;
  particles.vy[extra + 1] = 0;
  particles.vz[extra + 1] = 0;
  return particles;
}

flip::Particles half_sealed_tank(bool left_sealed, int resolution = 32) {
  flip::Scenario full_side;
  full_side.origin = {left_sealed ? 0.0f : 0.5f, 0, 0};
  full_side.size = {0.5f, 1.0f, 1.0f};
  full_side.samples = {resolution / 2, resolution, resolution};
  flip::Scenario open_side;
  open_side.origin = {left_sealed ? 0.5f : 0.0f, 0, 0};
  open_side.size = {0.5f, 0.5f, 1.0f};
  open_side.samples = {resolution / 2, resolution / 2, resolution};
  flip::Simulation a(resolution), b(resolution);
  a.reset(full_side);
  b.reset(open_side);
  flip::Particles out;
  const auto na = a.particles.size(), nb = b.particles.size();
  out.resize(na + nb);
  for (std::size_t i = 0; i < na; ++i) {
    out.x[i] = a.particles.x[i];
    out.y[i] = a.particles.y[i];
    out.z[i] = a.particles.z[i];
  }
  for (std::size_t i = 0; i < nb; ++i) {
    out.x[na + i] = b.particles.x[i];
    out.y[na + i] = b.particles.y[i];
    out.z[na + i] = b.particles.z[i];
  }
  return out;
}

double max_marker_position_error(const flip::MultirateSimulation &coupled,
                                 const flip::Particles &reference) {
  double maximum = 0;
  for (bool left : {true, false}) {
    const auto &domain = coupled.domain(left);
    const auto &p = domain.particles();
    const auto &ids = domain.ids();
    for (std::size_t i = 0; i < ids.size(); ++i) {
      const auto id = ids[i];
      const double dx = double(p.x[i]) - reference.x[id];
      const double dy = double(p.y[i]) - reference.y[id];
      const double dz = double(p.z[i]) - reference.z[id];
      maximum = std::max(maximum, std::sqrt(dx * dx + dy * dy + dz * dz));
    }
  }
  return maximum;
}

}  // namespace

TEST_CASE("Multirate FLIP projects both orders of a noninteger ratio",
          "[multirate]") {
  constexpr double window = 1.0 / 128;
  const auto initial = pool(0);
  for (bool left_fast : {false, true}) {
    flip::MultirateSimulation sim;
    sim.reset(initial);
    const double left = window / (left_fast ? 3. : 2.);
    const double right = window / (left_fast ? 2. : 3.);
    const auto result = sim.advance(window, left, right);
    REQUIRE(result.accepted);
    CHECK(result.local_steps[0] == (left_fast ? 3 : 2));
    CHECK(result.local_steps[1] == (left_fast ? 2 : 3));
    CHECK(sim.time_seconds() == window);
    CHECK(result.max_divergence < 1e-4);
    CHECK(result.volume_mismatch_m3 < 1e-10);
    CHECK(sim.domain(true).ids().size() + sim.domain(false).ids().size() ==
          initial.size());
  }
}

TEST_CASE("Rejected multirate window preserves accepted marker ownership",
          "[multirate]") {
  constexpr double window = 1.0 / 128;
  auto initial = pool(0.05f);
  const auto i = initial.size();
  initial.resize(i + 1);
  initial.x[i] = 0.4999999f;
  initial.y[i] = 0.015625f;
  initial.z[i] = 0.015625f;
  initial.vx[i] = 0.05f;
  flip::MultirateSimulation retry, clean;
  retry.reset(initial);
  clean.reset(initial);
  const auto result = retry.advance(window, window / 2, window / 3, 2, 1e-12);
  REQUIRE_FALSE(result.accepted);
  REQUIRE(result.crossings > 0);
  REQUIRE(retry.time_seconds() == 0);
  for (bool left : {true, false}) {
    CHECK(retry.domain(left).ids() == clean.domain(left).ids());
    CHECK(retry.domain(left).particles().x == clean.domain(left).particles().x);
  }

  const auto replay = retry.advance_with_retry(window, window / 2, window / 3);
  INFO(replay.iterations << " " << replay.interface_pressure_residual);
  REQUIRE(replay.accepted);
  const double duration = replay.duration_seconds;
  REQUIRE(clean.advance(duration, duration / 2, duration / 3).accepted);
  for (bool left : {true, false}) {
    CHECK(retry.domain(left).ids() == clean.domain(left).ids());
    CHECK(retry.domain(left).particles().x == clean.domain(left).particles().x);
    CHECK(retry.domain(left).particles().vx ==
          clean.domain(left).particles().vx);
  }
}

TEST_CASE("Multirate FLIP rejects invalid window and convergence settings",
          "[multirate]") {
  flip::MultirateSimulation sim;
  CHECK_THROWS_AS(sim.advance(0, 0.01, 0.02), std::invalid_argument);
  CHECK_THROWS_AS(sim.advance(0.01, 0.01, 0.02, 0), std::invalid_argument);
  CHECK_THROWS_AS(sim.advance(0.01, 0.01, 0.02, 4, 0), std::invalid_argument);
  CHECK(sim.time_seconds() == 0);
}

TEST_CASE("Multirate retry preserves state when no float step can advance",
          "[multirate]") {
  flip::MultirateSimulation sim;
  const auto result = sim.advance_with_retry(1e-50, 1e-50, 1e-50);
  CHECK_FALSE(result.accepted);
  CHECK(sim.time_seconds() == 0);
}

TEST_CASE("FLIP retention composes across independent timesteps",
          "[multirate]") {
  constexpr float dt = 1.0f / 240;
  constexpr float retention = 0.95f;
  const float first = flip::timestep_flip_ratio(retention, 0.4f * dt);
  const float second = flip::timestep_flip_ratio(retention, 0.6f * dt);
  CHECK(first * second == Catch::Approx(retention));
  CHECK(flip::timestep_flip_ratio(retention, dt) == retention);
  CHECK(flip::timestep_flip_ratio(0, dt / 2) == 0);
  CHECK(flip::timestep_flip_ratio(1, dt / 2) == 1);
}

TEST_CASE("Multirate FLIP couples fully wet domains with nonzero seam flow",
          "[multirate]") {
  constexpr int resolution = 16;
  constexpr double window = 1.0 / 120;
  const auto initial = full_box_vortex(true, resolution);

  // 1:1 equal-step check against the unsplit reference.
  flip::Simulation reference(resolution);
  reference.particles = initial;
  reference.flip_ratio =
      flip::timestep_flip_ratio(0.95f, static_cast<float>(window));
  reference.step(static_cast<float>(window));

  flip::MultirateSimulation equal(resolution);
  equal.reset(initial);
  const auto eq = equal.advance(window, window, window, 48, 5e-4);
  REQUIRE(eq.accepted);
  CHECK(eq.max_divergence < 1e-4);
  CHECK(std::abs(eq.volume_m3) < 1e-12);
  CHECK(eq.volume_mismatch_m3 < 1e-12);
  CHECK(max_marker_position_error(equal, reference.particles) < 2e-5);

  // 2:3 multirate over two windows, including crossings in both directions.
  flip::MultirateSimulation multi(resolution);
  multi.reset(initial);
  std::size_t total_crossings = 0;
  for (int step = 0; step < 2; ++step) {
    const auto r = multi.advance_with_retry(window, window / 2, window / 3);
    REQUIRE(r.accepted);
    CHECK(r.max_divergence < 1e-4);
    CHECK(std::abs(r.volume_m3) < 1e-12);
    CHECK(r.volume_mismatch_m3 < 1e-12);
    total_crossings += r.crossings;
  }
  CHECK(total_crossings >= 2);
  CHECK(multi.domain(true).ids().size() + multi.domain(false).ids().size() ==
        initial.size());
}

TEST_CASE("Multirate FLIP couples a sealed domain with a free-surface peer",
          "[multirate]") {
  constexpr int resolution = 16;
  constexpr double window = 1.0 / 120;
  const auto left_initial = half_sealed_tank(true, resolution);
  flip::Simulation reference(resolution);
  reference.particles = left_initial;
  reference.flip_ratio =
      flip::timestep_flip_ratio(0.95f, static_cast<float>(window));
  reference.step(static_cast<float>(window));

  flip::MultirateSimulation equal(resolution);
  equal.reset(left_initial);
  const auto eq = equal.advance(window, window, window, 96, 3e-3);
  REQUIRE(eq.accepted);
  CHECK(eq.max_divergence < 1e-4);
  CHECK(std::abs(eq.volume_m3) < 1e-12);
  CHECK(eq.pressure_impulse_n_s > 0);
  CHECK(max_marker_position_error(equal, reference.particles) < 1e-4);

  for (bool left_sealed : {true, false}) {
    CAPTURE(left_sealed);
    flip::MultirateSimulation multi(resolution);
    multi.reset(left_sealed ? left_initial
                            : half_sealed_tank(false, resolution));
    const auto mr = multi.advance_with_retry(window, window / 2, window / 3);
    REQUIRE(mr.accepted);
    CHECK(mr.max_divergence < 1e-4);
    CHECK(std::abs(mr.volume_m3) < 1e-12);
    CHECK(mr.pressure_impulse_n_s > 0);
  }
}

TEST_CASE("Multirate FLIP handles a domain sealing mid-window", "[multirate]") {
  // Start with one empty cell in the left half and a fast marker about to
  // enter it on the first advection segment so the left half seals mid-window.
  auto initial = full_box_vortex(true);
  constexpr float cell_size = 1.0f / 32;
  std::size_t removed = initial.size();
  for (std::size_t i = 0; i < initial.size(); ++i) {
    if (initial.x[i] < cell_size && initial.y[i] > 1.0f - cell_size &&
        initial.z[i] < cell_size) {
      removed = i;
      break;
    }
  }
  REQUIRE(removed < initial.size());
  // Place that marker just below the empty cell moving upward so it enters on
  // the first advection interval while leaving its origin cell still occupied.
  initial.x[removed] = 0.5f * cell_size;
  initial.y[removed] = 1.0f - cell_size - 1e-4f;
  initial.z[removed] = 0.5f * cell_size;
  initial.vx[removed] = 0;
  initial.vy[removed] = 0.5f;
  initial.vz[removed] = 0;

  constexpr double window = 1.0 / 120;
  flip::MultirateSimulation sim;
  sim.reset(initial);
  const auto result = sim.advance(window, window / 2, window / 3);
  REQUIRE(result.accepted);
  CHECK(result.max_divergence < 1e-4);
  CHECK(std::abs(result.volume_m3) < 1e-12);
}

TEST_CASE(
    "Equal-step multirate partition error shrinks with pressure tolerance",
    "[multirate]") {
  constexpr double window = 1.0 / 120;
  auto initial = pool(0.15f);
  flip::Simulation reference;
  reference.particles = initial;
  reference.flip_ratio =
      flip::timestep_flip_ratio(0.95f, static_cast<float>(window));
  for (int step = 0; step < 6; ++step)
    reference.step(static_cast<float>(window));

  auto run = [&](double tolerance) {
    flip::MultirateSimulation sim;
    sim.reset(initial);
    for (int step = 0; step < 6; ++step) {
      const auto r =
          sim.advance_with_retry(window, window, window, 96, tolerance);
      REQUIRE(r.accepted);
    }
    return max_marker_position_error(sim, reference.particles);
  };

  const double coarse = run(6e-3);
  const double tight = run(3e-4);
  CHECK(tight < coarse * 0.25);
}

TEST_CASE("Multirate FLIP supports non-default grid resolutions",
          "[multirate]") {
  REQUIRE_THROWS_AS(flip::MultirateSimulation(6), std::invalid_argument);
  REQUIRE_THROWS_AS(flip::MultirateSimulation(15), std::invalid_argument);

  constexpr double window = 1.0 / 120;
  for (int resolution : {16, 24}) {
    CAPTURE(resolution);
    flip::Scenario pool_scenario;
    pool_scenario.origin = {0, 0, 0};
    pool_scenario.size = {1, 0.25f, 1};
    pool_scenario.samples = {resolution, resolution / 4, resolution};
    pool_scenario.velocity = {0.1f, 0, 0};
    flip::Simulation seed(resolution);
    seed.reset(pool_scenario);

    flip::MultirateSimulation multi(resolution);
    multi.reset(seed.particles);
    const auto free_surface = multi.advance(window, window / 2, window / 3);
    REQUIRE(free_surface.accepted);
    CHECK(free_surface.max_divergence < 1e-4);
    CHECK(free_surface.volume_mismatch_m3 < 1e-10);
    CHECK(multi.domain(true).resolution() == resolution);
    CHECK(multi.domain(false).resolution() == resolution);

    // Sealed domain at the same non-default resolution.
    flip::Scenario full_scenario;
    full_scenario.origin = {0, 0, 0};
    full_scenario.size = {1, 1, 1};
    full_scenario.samples = {resolution, resolution, resolution};
    seed.reset(full_scenario);
    auto sealed_particles = seed.particles;
    for (std::size_t i = 0; i < sealed_particles.size(); ++i) {
      const double x = sealed_particles.x[i], y = sealed_particles.y[i];
      sealed_particles.vx[i] =
          static_cast<float>(0.3 * std::sin(std::numbers::pi * x) *
                             std::cos(std::numbers::pi * y));
      sealed_particles.vy[i] =
          static_cast<float>(-0.3 * std::cos(std::numbers::pi * x) *
                             std::sin(std::numbers::pi * y));
    }

    flip::Simulation reference(resolution);
    reference.particles = sealed_particles;
    reference.flip_ratio =
        flip::timestep_flip_ratio(0.95f, static_cast<float>(window));
    reference.step(static_cast<float>(window));

    flip::MultirateSimulation sealed_sim(resolution);
    sealed_sim.reset(sealed_particles);
    const auto eq = sealed_sim.advance(window, window, window, 48, 5e-4);
    REQUIRE(eq.accepted);
    CHECK(eq.max_divergence < 1e-4);
    CHECK(std::abs(eq.volume_m3) < 1e-12);
    CHECK(max_marker_position_error(sealed_sim, reference.particles) < 5e-5);
  }
}
