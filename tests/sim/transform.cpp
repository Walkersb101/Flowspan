#include "sim/transform.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <numbers>
#include <stdexcept>

TEST_CASE("RigidTransform3D round-trips points and vectors", "[sim]") {
  const float angle = std::numbers::pi_v<float> / 4.0f;
  const sim::RigidTransform3D transform =
      sim::RigidTransform3D::rotation_z(angle, {1.5f, 0.25f, -0.5f});

  const std::array<float, 3> local_point{0.4f, 0.2f, 0.1f};
  const auto world_point = transform.point_to_world(local_point);
  const auto recovered_point = transform.point_to_local(world_point);
  for (int axis = 0; axis < 3; ++axis)
    CHECK(recovered_point[axis] ==
          Catch::Approx(local_point[axis]).margin(1e-6f));

  const std::array<float, 3> world_gravity{0.0f, -9.81f, 0.0f};
  const auto local_gravity = transform.vector_to_local(world_gravity);
  const float inv_sqrt2 = 1.0f / std::sqrt(2.0f);
  CHECK(local_gravity[0] == Catch::Approx(-9.81f * inv_sqrt2).margin(1e-5f));
  CHECK(local_gravity[1] == Catch::Approx(-9.81f * inv_sqrt2).margin(1e-5f));
  CHECK(local_gravity[2] == Catch::Approx(0.0f).margin(1e-6f));
}

TEST_CASE("RigidTransform3D rejects non-orthonormal or reflected bases",
          "[sim]") {
  CHECK_THROWS_AS(
      sim::RigidTransform3D({0, 0, 0}, {std::array<float, 3>{2, 0, 0},
                                        std::array<float, 3>{0, 1, 0},
                                        std::array<float, 3>{0, 0, 1}}),
      std::invalid_argument);
  CHECK_THROWS_AS(
      sim::RigidTransform3D({0, 0, 0}, {std::array<float, 3>{-1, 0, 0},
                                        std::array<float, 3>{0, 1, 0},
                                        std::array<float, 3>{0, 0, 1}}),
      std::invalid_argument);
}
