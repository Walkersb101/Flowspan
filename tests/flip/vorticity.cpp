#include "flip/vorticity.hpp"

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

#include "flip/simulation.hpp"

namespace {

constexpr float kGravity = 9.81f;

double compute_grid_enstrophy(const flip::MacGrid &grid) {
  const auto &cells = grid.cells;
  const int nx = cells.nx;
  const int ny = cells.ny;
  const int nz = cells.nz;
  const float h = cells.spacing;
  const float inv_2h = 0.5f / h;

  const auto uc = [&](int i, int j, int k) {
    return 0.5f * (grid.velocity.u(i, j, k) + grid.velocity.u(i + 1, j, k));
  };
  const auto vc = [&](int i, int j, int k) {
    return 0.5f * (grid.velocity.v(i, j, k) + grid.velocity.v(i, j + 1, k));
  };
  const auto wc = [&](int i, int j, int k) {
    return 0.5f * (grid.velocity.w(i, j, k) + grid.velocity.w(i, j, k + 1));
  };

  double sum_sq = 0.0;
  for (int k = 1; k < nz - 1; ++k) {
    for (int j = 1; j < ny - 1; ++j) {
      for (int i = 1; i < nx - 1; ++i) {
        if (grid.cell_types[cells.index(i, j, k)] != flip::CellType::fluid)
          continue;
        const float dw_dy = (wc(i, j + 1, k) - wc(i, j - 1, k)) * inv_2h;
        const float dv_dz = (vc(i, j, k + 1) - vc(i, j, k - 1)) * inv_2h;
        const float du_dz = (uc(i, j, k + 1) - uc(i, j, k - 1)) * inv_2h;
        const float dw_dx = (wc(i + 1, j, k) - wc(i - 1, j, k)) * inv_2h;
        const float dv_dx = (vc(i + 1, j, k) - vc(i - 1, j, k)) * inv_2h;
        const float du_dy = (uc(i, j + 1, k) - uc(i, j - 1, k)) * inv_2h;

        const double ox = dw_dy - dv_dz;
        const double oy = du_dz - dw_dx;
        const double oz = dv_dx - du_dy;
        sum_sq += ox * ox + oy * oy + oz * oz;
      }
    }
  }
  const double cell_volume = static_cast<double>(h) * h * h;
  return 0.5 * sum_sq * cell_volume;
}

double mean_mechanical_energy(const flip::Particles &particles) {
  double total = 0.0;
  for (std::size_t i = 0; i < particles.size(); ++i) {
    const double vx = particles.vx[i];
    const double vy = particles.vy[i];
    const double vz = particles.vz[i];
    const double ke = 0.5 * (vx * vx + vy * vy + vz * vz);
    const double pe = static_cast<double>(kGravity) * particles.y[i];
    total += ke + pe;
  }
  return particles.size() > 0 ? total / static_cast<double>(particles.size())
                              : 0.0;
}

double mean_angular_speed_xy(const flip::Particles &particles) {
  constexpr double kCenter = 0.5;
  constexpr double kMinRadius = 0.05;
  double sum = 0.0;
  std::size_t count = 0;
  for (std::size_t i = 0; i < particles.size(); ++i) {
    const double dx = particles.x[i] - kCenter;
    const double dy = particles.y[i] - kCenter;
    const double r2 = dx * dx + dy * dy;
    if (r2 < kMinRadius * kMinRadius) continue;
    // Counterclockwise angular velocity (r x v)_z / r^2.
    sum += (dx * particles.vy[i] - dy * particles.vx[i]) / r2;
    ++count;
  }
  return count > 0 ? sum / static_cast<double>(count) : 0.0;
}

flip::Simulation make_seeded_vortex(int resolution, float confinement) {
  constexpr int kSamplesPerCell = 2;
  constexpr float kCenter = 0.5f;
  constexpr float kCoreRadius = 0.16f;
  constexpr float kPeakAngularVelocity = 4.0f;

  flip::Simulation sim(resolution);
  flip::Scenario block;
  block.origin = {0.0f, 0.0f, 0.0f};
  block.size = {1.0f, 1.0f, 1.0f};
  block.samples = {resolution * kSamplesPerCell, resolution * kSamplesPerCell,
                   resolution * kSamplesPerCell};
  block.velocity = {0.0f, 0.0f, 0.0f};
  sim.reset(block);
  sim.vorticity_confinement = confinement;

  const float inv_two_sigma2 = 1.0f / (2.0f * kCoreRadius * kCoreRadius);
  for (std::size_t i = 0; i < sim.particles.size(); ++i) {
    const float dx = sim.particles.x[i] - kCenter;
    const float dy = sim.particles.y[i] - kCenter;
    const float r2 = dx * dx + dy * dy;
    const float angular = kPeakAngularVelocity * std::exp(-r2 * inv_two_sigma2);
    sim.particles.vx[i] = -dy * angular;
    sim.particles.vy[i] = dx * angular;
    sim.particles.vz[i] = 0.0f;
  }
  return sim;
}

}  // namespace

TEST_CASE("Vorticity confinement validates inputs", "[vorticity]") {
  flip::MacGrid grid(16);
  REQUIRE_THROWS_AS(flip::apply_vorticity_confinement(grid, 0.0f, 1.0f),
                    std::invalid_argument);
  REQUIRE_THROWS_AS(flip::apply_vorticity_confinement(grid, -0.01f, 1.0f),
                    std::invalid_argument);
  REQUIRE_THROWS_AS(flip::apply_vorticity_confinement(
                        grid, std::numeric_limits<float>::quiet_NaN(), 1.0f),
                    std::invalid_argument);
  REQUIRE_THROWS_AS(flip::apply_vorticity_confinement(grid, 0.01f, -0.5f),
                    std::invalid_argument);
  REQUIRE_THROWS_AS(flip::apply_vorticity_confinement(
                        grid, 0.01f, std::numeric_limits<float>::infinity()),
                    std::invalid_argument);

  flip::Simulation sim(16);
  sim.vorticity_confinement = -1.0f;
  REQUIRE_THROWS_AS(sim.step(1.0f / 120.0f), std::invalid_argument);
  sim.vorticity_confinement = std::numeric_limits<float>::quiet_NaN();
  REQUIRE_THROWS_AS(sim.step(1.0f / 120.0f), std::invalid_argument);
}

TEST_CASE(
    "Uniform and irrotational velocity fields produce zero confinement force",
    "[vorticity]") {
  constexpr int kResolution = 16;
  constexpr float kDt = 1.0f / 60.0f;
  constexpr float kStrength = 2.5f;

  SECTION("Uniform velocity field") {
    flip::MacGrid grid(kResolution);
    std::ranges::fill(grid.cell_types, flip::CellType::fluid);
    std::ranges::fill(grid.velocity.u.values, 1.5f);
    std::ranges::fill(grid.velocity.v.values, -0.75f);
    std::ranges::fill(grid.velocity.w.values, 0.25f);

    const auto u_before = grid.velocity.u.values;
    const auto v_before = grid.velocity.v.values;
    const auto w_before = grid.velocity.w.values;

    flip::apply_vorticity_confinement(grid, kDt, kStrength);

    REQUIRE(grid.velocity.u.values == u_before);
    REQUIRE(grid.velocity.v.values == v_before);
    REQUIRE(grid.velocity.w.values == w_before);
  }

  SECTION("Irrotational potential flow u = (x, -y, 0)") {
    flip::MacGrid grid(kResolution);
    std::ranges::fill(grid.cell_types, flip::CellType::fluid);
    const float h = grid.cells.spacing;

    for (auto [i, j, k] : grid.velocity.u.cells())
      grid.velocity.u(i, j, k) = static_cast<float>(i) * h;
    for (auto [i, j, k] : grid.velocity.v.cells())
      grid.velocity.v(i, j, k) = -static_cast<float>(j) * h;
    std::ranges::fill(grid.velocity.w.values, 0.0f);

    const auto u_before = grid.velocity.u.values;
    const auto v_before = grid.velocity.v.values;
    const auto w_before = grid.velocity.w.values;

    flip::apply_vorticity_confinement(grid, kDt, kStrength);

    REQUIRE(grid.velocity.u.values == u_before);
    REQUIRE(grid.velocity.v.values == v_before);
    REQUIRE(grid.velocity.w.values == w_before);
  }
}

TEST_CASE("Vorticity confinement skips boundary wall faces and zero strength",
          "[vorticity]") {
  constexpr int kResolution = 12;
  constexpr float kDt = 1.0f / 60.0f;
  flip::MacGrid grid(kResolution);
  std::ranges::fill(grid.cell_types, flip::CellType::fluid);

  const float h = grid.cells.spacing;
  for (auto [i, j, k] : grid.velocity.u.cells()) {
    const float x = static_cast<float>(i) * h - 0.5f;
    const float y = (static_cast<float>(j) + 0.5f) * h - 0.5f;
    grid.velocity.u(i, j, k) = -y * std::exp(-(x * x + y * y) * 16.0f);
  }
  for (auto [i, j, k] : grid.velocity.v.cells()) {
    const float x = (static_cast<float>(i) + 0.5f) * h - 0.5f;
    const float y = static_cast<float>(j) * h - 0.5f;
    grid.velocity.v(i, j, k) = x * std::exp(-(x * x + y * y) * 16.0f);
  }
  grid.enforce_walls();

  const auto u_before = grid.velocity.u.values;
  const auto v_before = grid.velocity.v.values;
  const auto w_before = grid.velocity.w.values;

  flip::apply_vorticity_confinement(grid, kDt, 0.0f);
  REQUIRE(grid.velocity.u.values == u_before);
  REQUIRE(grid.velocity.v.values == v_before);
  REQUIRE(grid.velocity.w.values == w_before);

  flip::apply_vorticity_confinement(grid, kDt, 2.0f);
  CHECK(grid.velocity.u.values != u_before);
  CHECK(grid.velocity.v.values != v_before);
  for (int k = 0; k < kResolution; ++k) {
    for (int j = 0; j < kResolution; ++j) {
      REQUIRE(grid.velocity.u(0, j, k) == 0.0f);
      REQUIRE(grid.velocity.u(kResolution, j, k) == 0.0f);
    }
    for (int i = 0; i < kResolution; ++i) {
      REQUIRE(grid.velocity.v(i, 0, k) == 0.0f);
      REQUIRE(grid.velocity.v(i, kResolution, k) == 0.0f);
    }
  }
  for (int j = 0; j < kResolution; ++j) {
    for (int i = 0; i < kResolution; ++i) {
      REQUIRE(grid.velocity.w(i, j, 0) == 0.0f);
      REQUIRE(grid.velocity.w(i, j, kResolution) == 0.0f);
    }
  }
}

TEST_CASE("Hydrostatic rest remains at rest with vorticity confinement enabled",
          "[vorticity]") {
  constexpr int kResolution = 16;
  constexpr int kSamplesPerCell = 2;
  constexpr int kSteps = 10;
  constexpr float kDt = 1.0f / 120.0f;
  constexpr float kStrength = 2.0f;
  constexpr float kRestSpeedTolerance = 1e-4f;

  flip::Simulation sim(kResolution);
  flip::Scenario tank;
  tank.origin = {0.0f, 0.0f, 0.0f};
  tank.size = {1.0f, 0.5f, 1.0f};
  tank.samples = {kResolution * kSamplesPerCell,
                  (kResolution / 2) * kSamplesPerCell,
                  kResolution * kSamplesPerCell};
  tank.velocity = {0.0f, 0.0f, 0.0f};
  sim.reset(tank);
  sim.vorticity_confinement = kStrength;

  for (int step = 0; step < kSteps; ++step) sim.step(kDt);

  const auto diag = sim.diagnostics();
  CHECK(std::isfinite(diag.max_speed));
  CHECK(diag.max_speed < kRestSpeedTolerance);
  CHECK(diag.max_abs_divergence < 1e-3f);
}

TEST_CASE(
    "Vorticity confinement preserves vortex strength while staying bounded",
    "[vorticity]") {
  constexpr int kResolution = 16;
  constexpr int kSteps = 20;
  constexpr float kDt = 1.0f / 120.0f;
  constexpr float kStrength = 2.0f;

  flip::Simulation baseline = make_seeded_vortex(kResolution, 0.0f);
  flip::Simulation confined = make_seeded_vortex(kResolution, kStrength);

  const float initial_max_speed = confined.diagnostics().max_speed;
  const double initial_energy = mean_mechanical_energy(confined.particles);

  // Allow modest energy injection from confinement while guarding against
  // exponential blow-up.
  constexpr float kMaxSpeedFactor = 3.0f;
  constexpr double kMaxEnergyFactor = 1.5;

  for (int step = 0; step < kSteps; ++step) {
    baseline.step(kDt);
    confined.step(kDt);

    const auto diag = confined.diagnostics();
    const double energy = mean_mechanical_energy(confined.particles);
    REQUIRE(std::isfinite(diag.max_speed));
    REQUIRE(std::isfinite(energy));
    REQUIRE(diag.max_speed <= kMaxSpeedFactor * initial_max_speed);
    REQUIRE(energy <= kMaxEnergyFactor * initial_energy);
  }

  const double baseline_enstrophy = compute_grid_enstrophy(baseline.grid);
  const double confined_enstrophy = compute_grid_enstrophy(confined.grid);
  const double baseline_angular = mean_angular_speed_xy(baseline.particles);
  const double confined_angular = mean_angular_speed_xy(confined.particles);

  CAPTURE(baseline_enstrophy, confined_enstrophy, baseline_angular,
          confined_angular);
  CHECK(confined_enstrophy > baseline_enstrophy);
  CHECK(confined_angular > baseline_angular);
}
