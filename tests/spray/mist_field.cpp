#include "spray/mist_field.hpp"

#include <array>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>

namespace {

using Catch::Matchers::WithinAbs;
constexpr auto still_air = [](auto) { return std::array{0.0f, 0.0f, 0.0f}; };
constexpr auto no_solids = [](auto) { return false; };
constexpr spray::MistOptions passive_mist{.settling_speed_ms = 0.0f,
                                          .dissipation_rate_s = 0.0f,
                                          .diffusion_m2_s = 0.0f};

}  // namespace

TEST_CASE("Mist splats and samples at cell centers", "[sim][mist]") {
  spray::MistField mist({2, 2, 2, 0.5f, {2.0f, -1.0f, 3.0f}}, passive_mist);
  mist.add_density({2.5f, -0.5f, 3.5f}, 4.0f);

  CHECK(mist.sample({2.25f, -0.75f, 3.25f}) == 0.5f);
  CHECK(mist.sample({2.75f, -0.25f, 3.75f}) == 0.5f);
  CHECK(mist.sample({2.5f, -0.5f, 3.5f}) == 0.5f);
  CHECK(mist.total_mass() == 0.5);
  CHECK(mist.sample({3.0f, -0.5f, 3.5f}) == 0.0f);

  mist.add_density({2.25f, -0.75f, 3.25f}, 2.0f);
  CHECK(mist.max_density() == 1.0f);
  CHECK(mist.sample({2.5f, -0.5f, 3.5f}) == 0.5625f);
  mist.add_density({2.25f, -0.75f, 3.25f}, -2.0f);
  CHECK(mist.sample({2.25f, -0.75f, 3.25f}) == 0.0f);
  mist.clear();
  CHECK(mist.total_mass() == 0.0);
  CHECK(mist.max_density() == 0.0f);
}

TEST_CASE("Mist drifts downwind and settles", "[sim][mist]") {
  auto options = passive_mist;
  options.settling_speed_ms = spray::MistOptions{}.settling_speed_ms;
  const sim::Lattice3D lattice(12, 12, 3, 0.125f);
  spray::MistField mist(lattice, options);
  constexpr std::array offset{0.5f, 0.5f, 0.5f};
  const auto start = lattice.position(2, 9, 1, offset);
  mist.add_density(start, 1.0f);
  const double initial_mass = mist.total_mass();

  constexpr float wind_speed = 0.5f;
  constexpr float dt = 0.25f;
  constexpr int steps = 8;
  const auto wind = [](auto) { return std::array{wind_speed, 0.0f, 0.0f}; };
  for (int step = 0; step < steps; ++step) mist.step(dt, wind, no_solids);

  std::array<double, 3> first_moment{};
  double density_sum = 0.0;
  for (auto [i, j, k] : lattice.cells()) {
    const auto center = lattice.position(i, j, k, offset);
    const double density = mist.sample(center);
    density_sum += density;
    for (std::size_t axis = 0; axis < center.size(); ++axis)
      first_moment[axis] += density * center[axis];
  }
  REQUIRE(density_sum > 0.0);
  CHECK_THAT(first_moment[0] / density_sum,
             WithinAbs(start[0] + wind_speed * steps * dt, 1e-6));
  CHECK_THAT(
      first_moment[1] / density_sum,
      WithinAbs(start[1] - options.settling_speed_ms * steps * dt, 1e-6));
  CHECK_THAT(first_moment[2] / density_sum, WithinAbs(start[2], 1e-6));
  CHECK_THAT(mist.total_mass(), WithinAbs(initial_mass, 1e-9));
}

TEST_CASE("Solid mist cells neither retain nor donate density", "[sim][mist]") {
  auto options = passive_mist;
  options.diffusion_m2_s = 0.05f;
  spray::MistField mist({3, 1, 1}, options);
  const auto obstacle = [](auto position) { return position[0] == 1.5f; };
  const auto wind = [](auto) { return std::array{1.0f, 0.0f, 0.0f}; };
  mist.add_density({0.5f, 0.5f, 0.5f}, 1.0f);
  mist.add_density({1.5f, 0.5f, 0.5f}, 1.0f);
  mist.step(1.0f, wind, obstacle);
  CHECK(mist.total_mass() == 0.0);

  mist.add_density({0.5f, 0.5f, 0.5f}, 1.0f);
  mist.step(1.0f, still_air, obstacle);
  CHECK(mist.sample({0.5f, 0.5f, 0.5f}) == 1.0f);
  CHECK(mist.sample({1.5f, 0.5f, 0.5f}) == 0.0f);
  CHECK(mist.sample({2.5f, 0.5f, 0.5f}) == 0.0f);
}

TEST_CASE("Mist diffusion caps the six-face weight and preserves mass",
          "[sim][mist]") {
  auto options = passive_mist;
  options.diffusion_m2_s = 1.0f;
  spray::MistField mist({3, 3, 3}, options);
  mist.add_density({1.5f, 1.5f, 1.5f}, 1.0f);
  mist.step(10.0f, still_air, no_solids);
  CHECK(mist.sample({1.5f, 1.5f, 1.5f}) == 0.0f);
  CHECK(mist.sample({0.5f, 0.5f, 1.5f}) == 0.0f);
  CHECK_THAT(mist.sample({1.5f, 1.5f, 2.5f}), WithinAbs(1.0 / 6.0, 1e-7));
  for (int step = 0; step < 100; ++step) {
    mist.step(10.0f, still_air, no_solids);
    CHECK(mist.max_density() <= 1.0f / 6.0f);
  }
  CHECK_THAT(mist.total_mass(), WithinAbs(1.0, 1e-6));
}

TEST_CASE("Mist mass decays exponentially", "[sim][mist]") {
  auto options = passive_mist;
  options.dissipation_rate_s = 0.35f;
  options.diffusion_m2_s = 0.002f;
  spray::MistField mist({5, 5, 5, 0.5f}, options);
  mist.add_density({1.25f, 1.25f, 1.25f}, 1.0f);
  const double initial_mass = mist.total_mass();
  constexpr float dt = 0.25f;
  constexpr int steps = 20;
  for (int step = 0; step < steps; ++step) mist.step(dt, still_air, no_solids);
  CHECK_THAT(mist.total_mass(),
             WithinAbs(initial_mass * std::exp(-0.35 * steps * dt), 1e-7));
}

TEST_CASE("Mist PLY exports active centers with density and radius",
          "[sim][mist]") {
  const auto path =
      std::filesystem::temp_directory_path() /
      ("flowspan_mist_" + std::to_string(std::random_device{}()) + ".ply");
  spray::MistField mist({2, 1, 1, 0.5f, {2.0f, 0.0f, 0.0f}}, passive_mist);
  mist.add_density({2.25f, 0.25f, 0.25f}, 0.75f);
  mist.add_density({2.75f, 0.25f, 0.25f}, 0.005f);
  mist.write_mist_ply(path);

  std::ifstream file(path);
  for (const std::string expected :
       {"ply", "format ascii 1.0", "element vertex 1", "property float x",
        "property float y", "property float z", "property float density",
        "property float radius", "end_header"}) {
    std::string line;
    CHECK(std::getline(file, line));
    CHECK(line == expected);
  }
  float x{}, y{}, z{}, density{}, radius{};
  CHECK(static_cast<bool>(file >> x >> y >> z >> density >> radius));
  CHECK((std::array{x, y, z, density, radius} ==
         std::array{2.25f, 0.25f, 0.25f, 0.75f, 0.5f}));
  std::string extra;
  CHECK_FALSE(static_cast<bool>(file >> extra));
  file.close();
  std::filesystem::remove(path);
}

TEST_CASE("Mist rejects invalid options and timesteps", "[sim][mist]") {
  const sim::Lattice3D lattice(1, 1, 1);
  for (auto field : {&spray::MistOptions::settling_speed_ms,
                     &spray::MistOptions::dissipation_rate_s,
                     &spray::MistOptions::diffusion_m2_s,
                     &spray::MistOptions::max_density}) {
    auto options = passive_mist;
    options.*field = -1.0f;
    CHECK_THROWS_AS(spray::MistField(lattice, options), std::invalid_argument);
  }
  spray::MistField mist(lattice);
  for (float dt : {0.0f, -1.0f, std::numeric_limits<float>::quiet_NaN()})
    CHECK_THROWS_AS(mist.step(dt, still_air, no_solids), std::invalid_argument);
}
