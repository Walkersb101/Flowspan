#include "../../../src/flip/split/seam_projection.hpp"

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace {

using namespace flip::split_detail;

constexpr int n = flip::MacGrid::resolution;
constexpr int half = n / 2;
constexpr float h = flip::MacGrid::spacing;

double streamfunction(int i, int j, int res = n) {
  return std::sin(std::numbers::pi * i / res) *
         std::sin(std::numbers::pi * j / res);
}

double exact_u(int i, int j, int res = n) {
  const double spacing = 1.0 / res;
  return (streamfunction(i, j + 1, res) - streamfunction(i, j, res)) / spacing;
}

double exact_v(int i, int j, int res = n) {
  const double spacing = 1.0 / res;
  return -(streamfunction(i + 1, j, res) - streamfunction(i, j, res)) / spacing;
}

double exact_pressure(int i, int res = n) {
  const double x = (i + 0.5) / res;
  return x * x;
}

}  // namespace

TEST_CASE("Seam projection recovers a prescribed closed-box seam trace",
          "[split][multirate]") {
  constexpr std::array timesteps{0.007f, 0.003f};
  std::array<float, n * n> seam{};
  for (int k = 0; k < n; ++k)
    for (int j = 0; j < n; ++j)
      seam[k * n + j] = static_cast<float>(exact_u(half, j));

  for (bool left : {true, false}) {
    flip::MacGrid grid;
    const float dt = timesteps[left ? 0 : 1];
    std::ranges::fill(grid.cell_types, flip::CellType::fluid);
    for (auto [i, j, k] : grid.velocity.u.cells()) {
      const double gradient =
          i == 0 || i == n ? 0
                           : (exact_pressure(i) - exact_pressure(i - 1)) / h;
      const float mass = 0.5f + 0.1f * j;
      grid.weight.u(i, j, k) = mass;
      grid.velocity.u(i, j, k) =
          static_cast<float>(exact_u(i, j) + dt * gradient / mass);
    }
    for (auto [i, j, k] : grid.velocity.v.cells())
      grid.velocity.v(i, j, k) = static_cast<float>(exact_v(i, j));
    grid.enforce_walls();
    const auto result = project_with_seam_velocity(grid, left, dt, seam);
    REQUIRE(result.converged);
    CHECK(result.sealed);
    CHECK(result.max_divergence < 5e-5);

    const int begin = left ? 0 : half;
    double mean_pressure = 0;
    for (int i = begin; i < begin + half; ++i)
      mean_pressure += exact_pressure(i) / half;
    const double center_interpolation =
        (exact_pressure(half - 1) + exact_pressure(half)) / 2;
    for (int j : {0, n / 3, n - 1}) {
      CHECK(grid.velocity.u(half, j, n / 2) == seam[(n / 2) * n + j]);
      CHECK(result.wet[(n / 2) * n + j]);
      CHECK(std::abs(result.specific_pressure[(n / 2) * n + j] -
                     (center_interpolation - mean_pressure)) < 5e-4);
      CHECK(std::abs(grid.velocity.u(begin + half / 2, j, n / 2) -
                     exact_u(begin + half / 2, j)) < 1e-4);
    }
  }
}

TEST_CASE("Seam projection rejects incompatible closed-box flux",
          "[split][multirate]") {
  flip::MacGrid grid;
  std::ranges::fill(grid.cell_types, flip::CellType::fluid);
  std::array<float, n * n> seam{};
  seam[0] = 0.1f;
  const auto rejected = project_with_seam_velocity(grid, true, 0.007f, seam);
  CHECK_FALSE(rejected.converged);
  CHECK(rejected.sealed);
}

TEST_CASE("Seam projection requires valid seam data", "[split][multirate]") {
  flip::MacGrid grid;
  std::array<float, n * n> seam{};
  CHECK_THROWS_AS(project_with_seam_velocity(grid, true, 0, seam),
                  std::invalid_argument);
  CHECK_THROWS_AS(project_with_seam_velocity(grid, true, 0.01f, {}),
                  std::invalid_argument);
  seam[0] = INFINITY;
  CHECK_THROWS_AS(project_with_seam_velocity(grid, true, 0.01f, seam),
                  std::invalid_argument);
}

TEST_CASE("Seam projection requires a neighbor column before setting flux",
          "[split][multirate]") {
  flip::MacGrid grid(sim::Lattice3D{half, n, n, h});
  std::array<float, n * n> seam{};
  seam[0] = 0.25f;
  CHECK_THROWS_AS(project_with_seam_velocity(grid, true, 0.01f, seam),
                  std::invalid_argument);
  CHECK(grid.velocity.u(half, 0, 0) == 0.0f);
}

TEST_CASE("Seam projection corrects a free surface normal to z",
          "[split][multirate]") {
  flip::MacGrid grid;
  grid.cell_types[grid.cells.index(1, 1, 1)] = flip::CellType::fluid;
  grid.velocity.w(1, 1, 2) = 1;
  const std::array<float, n * n> seam{};
  const auto result = project_with_seam_velocity(grid, true, 0.01f, seam);
  REQUIRE(result.converged);
  CHECK_FALSE(result.sealed);
  CHECK(result.max_divergence < 1e-4);
  CHECK(grid.velocity.w(1, 1, 2) < 1);
}

TEST_CASE("Half-cell pressure traces recover the unsplit projection",
          "[split][multirate]") {
  for (bool right_wet : {false, true}) {
    CAPTURE(right_wet);
    flip::MacGrid initial;
    constexpr int j = 7, k = 9;
    initial.cell_types[initial.cells.index(half - 1, j, k)] =
        flip::CellType::fluid;
    if (right_wet)
      initial.cell_types[initial.cells.index(half, j, k)] =
          flip::CellType::fluid;
    initial.weight.u(half, j, k) = 0.01f;
    initial.weight.v(half - 1, j, k) = 3.6f;
    initial.velocity.v(half - 1, j, k) = 0.3f;
    constexpr float dt = 1.f / 240;
    auto global = initial;
    global.project(dt);
    REQUIRE(std::abs(global.velocity.u(half, j, k)) > 0.01f);
    std::array<float, n * n> seam{};
    const int face = k * n + j;
    seam[face] = global.velocity.u(half, j, k);

    auto left = initial;
    auto right = initial;
    const auto a = project_with_seam_velocity(left, true, dt, seam);
    const auto b = project_with_seam_velocity(right, false, dt, seam);
    REQUIRE(a.converged);
    REQUIRE(b.converged);
    CHECK(a.wet[face]);
    CHECK(b.wet[face] == right_wet);
    CHECK(std::abs(a.specific_pressure[face] - b.specific_pressure[face]) <
          1e-5f);
    CHECK(std::abs(left.velocity.v(half - 1, j, k) -
                   global.velocity.v(half - 1, j, k)) < 1e-6f);
    CHECK(a.max_divergence < 1e-4f);
    CHECK(b.max_divergence < 1e-4f);
  }
}

TEST_CASE("Sealed seam projection aligns gauges with the unsplit solver",
          "[split][multirate]") {
  for (bool both_sealed : {true, false}) {
    CAPTURE(both_sealed);
    flip::MacGrid initial;
    for (auto [i, j, k] : initial.pressure.cells()) {
      if (both_sealed || i < half || j < half)
        initial.cell_types[initial.cells.index(i, j, k)] =
            flip::CellType::fluid;
    }
    for (auto [i, j, k] : initial.velocity.u.cells()) {
      const double x = i * h;
      const double y = (j + 0.5) * h;
      initial.velocity.u(i, j, k) =
          static_cast<float>(0.2 * std::sin(std::numbers::pi * x) *
                                 std::cos(std::numbers::pi * y) +
                             0.15 * std::sin(std::numbers::pi * x));
    }
    for (auto [i, j, k] : initial.velocity.v.cells()) {
      const double x = (i + 0.5) * h;
      const double y = j * h;
      initial.velocity.v(i, j, k) =
          static_cast<float>(-0.2 * std::cos(std::numbers::pi * x) *
                                 std::sin(std::numbers::pi * y) -
                             9.81 * (1.0 / 120.0));
    }
    initial.enforce_walls();
    constexpr float dt = 1.0f / 120.0f;
    auto global = initial;
    global.project(dt);

    std::array<float, n * n> seam{};
    double mean_u = 0;
    for (int k = 0; k < n; ++k)
      for (int j = 0; j < n; ++j) {
        seam[k * n + j] = global.velocity.u(half, j, k);
        mean_u += seam[k * n + j];
      }
    mean_u /= seam.size();
    for (float &u : seam) u = static_cast<float>(double(u) - mean_u);
    for (int pass = 0; pass < 4; ++pass) {
      double sum = 0;
      for (float u : seam) sum += u;
      auto best = std::ranges::min_element(
          seam, [](float a, float b) { return std::abs(a) < std::abs(b); });
      *best = static_cast<float>(double(*best) - sum);
    }

    auto left = initial;
    auto right = initial;
    const auto a = project_with_seam_velocity(left, true, dt, seam);
    const auto b = project_with_seam_velocity(right, false, dt, seam);
    REQUIRE(a.converged);
    REQUIRE(b.converged);
    CHECK(a.sealed);
    CHECK(b.sealed == both_sealed);

    double mean_jump = 0;
    for (std::size_t f = 0; f < seam.size(); ++f)
      mean_jump += double(a.specific_pressure[f]) - b.specific_pressure[f];
    mean_jump /= seam.size();
    CHECK(std::abs(mean_jump) > 0.1);
    double max_centered = 0;
    for (std::size_t f = 0; f < seam.size(); ++f)
      max_centered =
          std::max(max_centered, std::abs(double(a.specific_pressure[f]) -
                                          b.specific_pressure[f] - mean_jump));
    CHECK(max_centered < 5e-5);

    const double shift_left = both_sealed ? -0.5 * mean_jump : -mean_jump;
    const double shift_right = both_sealed ? 0.5 * mean_jump : 0.0;
    double max_pressure_error = 0;
    for (auto [i, j, k] : initial.pressure.cells()) {
      if (initial.cell_types[initial.cells.index(i, j, k)] !=
          flip::CellType::fluid)
        continue;
      const double shifted =
          i < half ? double(left.pressure(i, j, k)) + shift_left
                   : double(right.pressure(i, j, k)) + shift_right;
      max_pressure_error = std::max(
          max_pressure_error, std::abs(shifted - global.pressure(i, j, k)));
    }
    CHECK(max_pressure_error < 1e-4);
  }
}

TEST_CASE("Seam projection works at non-default resolutions",
          "[split][multirate]") {
  for (int res : {16, 24}) {
    CAPTURE(res);
    const int half_res = res / 2;
    const double h_res = 1.0 / res;
    std::vector<float> seam(std::size_t(res) * res, 0.0f);
    for (int k = 0; k < res; ++k)
      for (int j = 0; j < res; ++j)
        seam[k * res + j] = static_cast<float>(exact_u(half_res, j, res));

    for (bool left : {true, false}) {
      flip::MacGrid grid(res);
      constexpr float dt = 0.005f;
      std::ranges::fill(grid.cell_types, flip::CellType::fluid);
      for (auto [i, j, k] : grid.velocity.u.cells()) {
        const double gradient =
            i == 0 || i == res
                ? 0
                : (exact_pressure(i, res) - exact_pressure(i - 1, res)) / h_res;
        const float mass = 0.5f + 0.1f * j;
        grid.weight.u(i, j, k) = mass;
        grid.velocity.u(i, j, k) =
            static_cast<float>(exact_u(i, j, res) + dt * gradient / mass);
      }
      for (auto [i, j, k] : grid.velocity.v.cells())
        grid.velocity.v(i, j, k) = static_cast<float>(exact_v(i, j, res));
      grid.enforce_walls();
      const auto result = project_with_seam_velocity(grid, left, dt, seam);
      REQUIRE(result.converged);
      CHECK(result.sealed);
      CHECK(result.specific_pressure.size() == std::size_t(res) * res);
      CHECK(result.wet.size() == std::size_t(res) * res);
      CHECK(result.max_divergence < 5e-5);
    }
  }
}

TEST_CASE("Seam pressure matches the unsplit subcell atmospheric interface",
          "[split][multirate]") {
  constexpr int j = 7, k = 9;
  constexpr int face = k * n + j;
  constexpr float dt = 1.f / 240;
  constexpr float wet_phi = -0.4f * h;
  constexpr float air_phi = 0.6f * h;
  for (bool wet_left : {true, false}) {
    CAPTURE(wet_left);
    flip::MacGrid initial;
    const int wet = wet_left ? half - 1 : half;
    const int air = wet_left ? half : half - 1;
    initial.cell_types[initial.cells.index(wet, j, k)] = flip::CellType::fluid;
    initial.phi(wet, j, k) = wet_phi;
    initial.phi(air, j, k) = air_phi;
    initial.weight.u(half, j, k) = 0.01f;
    initial.velocity.v(wet, j, k) = 0.3f;

    auto global = initial;
    global.project(dt);
    REQUIRE(std::abs(global.velocity.u(half, j, k)) > 0.01f);
    std::array<float, n * n> seam{};
    seam[face] = global.velocity.u(half, j, k);

    auto left = initial;
    auto right = initial;
    const auto a = project_with_seam_velocity(left, true, dt, seam);
    const auto b = project_with_seam_velocity(right, false, dt, seam);
    REQUIRE(a.converged);
    REQUIRE(b.converged);
    CHECK(a.wet[face] == wet_left);
    CHECK(b.wet[face] == !wet_left);
    CHECK(std::abs(a.specific_pressure[face] - b.specific_pressure[face]) <
          1e-5f);
  }
}
