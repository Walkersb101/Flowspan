#include "spray/spray.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <limits>

namespace {

using Catch::Matchers::WithinAbs;
constexpr std::array<float, 3> box_min{-10.0f, 0.0f, -10.0f};
constexpr std::array<float, 3> box_max{10.0f, 10.0f, 10.0f};
constexpr float radius_m = 0.001f;

}  // namespace

TEST_CASE("Spray follows the gravity-only Euler trajectory", "[sim][spray]") {
  spray::SprayParticles spray;
  spray.append({0.0f, 8.0f, 0.0f}, {2.0f, 0.0f, 0.0f}, radius_m, 2.0f);
  constexpr float dt = 0.125f;
  constexpr int steps = 8;
  for (int i = 0; i < steps; ++i)
    spray::advect_spray(spray, dt, {0.0f, -10.0f, 0.0f}, 0.0f, {}, box_min,
                        box_max);

  REQUIRE(spray.size() == 1);
  CHECK_THAT(spray.vy[0], WithinAbs(-10.0f, 1e-6));
  CHECK_THAT(spray.x[0], WithinAbs(2.0f, 1e-6));
  // Semi-implicit Euler sums the updated velocities from step 1 through N.
  CHECK_THAT(spray.y[0],
             WithinAbs(8.0f - 10.0f * dt * dt * steps * (steps + 1) / 2, 1e-6));
}

TEST_CASE("Spray drag deflects a droplet toward the air velocity",
          "[sim][spray]") {
  spray::SprayParticles spray;
  spray.append({0.0f, 5.0f, 0.0f}, {}, radius_m, 2.0f);
  const spray::AirSampler wind = [](auto position, auto &velocity) {
    CHECK(position == std::array{0.0f, 5.0f, 0.0f});
    velocity = {4.0f, 0.0f, 0.0f};
    return true;
  };
  spray::advect_spray(spray, 0.25f, {}, 1.0f, wind, box_min, box_max);
  REQUIRE(spray.size() == 1);
  CHECK_THAT(spray.vx[0], WithinAbs(2.0f, 1e-6));  // alpha = 1 / (1 + 1)
  CHECK_THAT(spray.x[0], WithinAbs(0.5f, 1e-6));
  CHECK(spray.y[0] == 5.0f);
}

TEST_CASE("Spray expires at its lifetime and clamps at box walls",
          "[sim][spray]") {
  spray::SprayParticles spray;
  spray.append({0.0f, 1.0f, 0.0f}, {}, radius_m, 0.25f);
  spray.append({0.0f, 0.1f, 0.0f}, {1.0f, -1.0f, 0.0f}, 2 * radius_m, 1.0f);
  spray::advect_spray(spray, 0.25f, {}, 1.0f, {}, box_min, box_max);
  REQUIRE(spray.size() == 1);
  CHECK(spray.radius[0] == 2 * radius_m);
  CHECK(spray.age[0] == 0.25f);
  CHECK(spray.y[0] == box_min[1]);
  CHECK(spray.vy[0] == 0.0f);
  CHECK(spray.vx[0] == 1.0f);
  spray.clear();
  CHECK(spray.empty());
  CHECK_NOTHROW(spray.validate());
}

TEST_CASE("Spray rejects invalid particles and integration inputs",
          "[sim][spray]") {
  spray::SprayParticles spray;
  constexpr float nan = std::numeric_limits<float>::quiet_NaN();
  CHECK_THROWS_AS(spray.append({}, {}, -radius_m, 1.0f), std::invalid_argument);
  CHECK_THROWS_AS(spray.append({}, {}, radius_m, 0.0f), std::invalid_argument);
  CHECK_THROWS_AS(spray.append({nan, 0.0f, 0.0f}, {}, radius_m, 1.0f),
                  std::invalid_argument);
  REQUIRE(spray.empty());
  spray.append({}, {}, radius_m, 1.0f);
  CHECK_THROWS_AS(
      spray::advect_spray(spray, 0.0f, {}, 1.0f, {}, box_min, box_max),
      std::invalid_argument);
  CHECK_THROWS_AS(
      spray::advect_spray(spray, 0.1f, {}, -1.0f, {}, box_min, box_max),
      std::invalid_argument);
  CHECK_THROWS_AS(
      spray::advect_spray(spray, 0.1f, {}, 1.0f, {}, box_max, box_min),
      std::invalid_argument);
  CHECK_THROWS_AS(spray::advect_spray(spray, 0.1f, {nan, 0.0f, 0.0f}, 1.0f, {},
                                      box_min, box_max),
                  std::invalid_argument);
  spray.vz.clear();
  CHECK_THROWS_AS(spray.validate(), std::invalid_argument);
}

TEST_CASE("Schiller-Naumann drag entrains fine 50 um mist in an air updraft",
          "[sim]") {
  spray::SprayParticles spray;
  spray.append({0.5f, 0.2f, 0.5f}, {0.0f, -1.0f, 0.0f}, 50.0e-6f, 2.0f);
  const auto updraft = [](std::array<float, 3>, std::array<float, 3> &u) {
    u = {0.0f, 1.5f, 0.0f};
    return true;
  };
  for (int s = 0; s < 40; ++s) {
    spray::advect_spray(spray, 0.005f, {0.0f, -9.81f, 0.0f}, 1.0f, updraft,
                        {0.0f, 0.0f, 0.0f}, {1.0f, 1.0f, 1.0f}, true);
  }
  REQUIRE(spray.size() == 1);
  CHECK(spray.vy[0] > 1.0f);
  CHECK(spray.y[0] > 0.35f);
}
