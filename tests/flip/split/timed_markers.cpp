#include "../../../src/flip/split/timed_markers.hpp"

#include <algorithm>
#include <array>
#include <catch2/catch_test_macros.hpp>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

flip::Particles endpoint(std::initializer_list<float> x) {
  flip::Particles p;
  p.resize(x.size());
  std::ranges::copy(x, p.x.begin());
  std::ranges::fill(p.y, 0.25f);
  std::ranges::fill(p.z, 0.75f);
  return p;
}

using flip::split_detail::MarkerAdvection;
using flip::split_detail::migrate_timed_markers;

}  // namespace

TEST_CASE("Multirate markers transfer with their ballistic delivery state",
          "[split][multirate]") {
  auto left = endpoint({0.99f, 0.375f});
  auto right = endpoint({0.25f, 0.625f});
  left.vx[0] = -0.35f;  // Bounced at the outer wall after crossing.
  right.vy[0] = 0.125f;
  const std::array left_affine{&left.c_ux, &left.c_uy, &left.c_uz,
                               &left.c_vx, &left.c_vy, &left.c_vz,
                               &left.c_wx, &left.c_wy, &left.c_wz};
  const std::array right_affine{&right.c_ux, &right.c_uy, &right.c_uz,
                                &right.c_vx, &right.c_vy, &right.c_vz,
                                &right.c_wx, &right.c_wy, &right.c_wz};
  std::array<float, 9> left_gradient{}, right_gradient{};
  for (std::size_t c = 0; c < left_gradient.size(); ++c) {
    (*left_affine[c])[0] = left_gradient[c] = float(c + 1);
    (*right_affine[c])[0] = right_gradient[c] = -float(c + 1);
  }
  const std::array<std::uint64_t, 2> left_ids{1, 3}, right_ids{0, 2};
  const std::array<float, 2> left_start_x{0.25f, 0.25f},
      right_start_x{0.75f, 0.75f};
  const std::array<float, 2> left_advected_x{1.25f, 0.375f};
  constexpr double start = 0.125, end = 0.1875;
  const MarkerAdvection a{left, left_ids, left_start_x, left_advected_x};
  const MarkerAdvection b{right, right_ids, right_start_x, right.x};

  const auto trial = migrate_timed_markers(a, b, start, end);
  REQUIRE(trial.left.ids == std::vector<std::uint64_t>{0, 3});
  REQUIRE(trial.right.ids == std::vector<std::uint64_t>{1, 2});
  CHECK(trial.left.particles.x == std::vector<float>{0.25f, 0.375f});
  CHECK(trial.right.particles.x == std::vector<float>{0.99f, 0.625f});
  CHECK(trial.left.particles.vy[0] == 0.125f);
  CHECK(trial.right.particles.vx[0] == -0.35f);
  REQUIRE(trial.crossings.size() == 2);
  CHECK(trial.crossings[0].time_seconds == start + (end - start) / 4);
  CHECK(trial.crossings[0].marker.id == 1);
  CHECK(trial.crossings[0].marker.x == 0.99f);
  CHECK_FALSE(trial.crossings[0].to_left);
  CHECK(trial.crossings[1].time_seconds == (start + end) / 2);
  CHECK(trial.crossings[1].marker.id == 0);
  CHECK(trial.crossings[1].to_left);
  CHECK(trial.crossings[0].marker.affine == left_gradient);
  CHECK(trial.crossings[1].marker.affine == right_gradient);
  CHECK(flip::split_detail::marker_at(trial.right.particles, 0, 1).affine ==
        left_gradient);
  CHECK(flip::split_detail::marker_at(trial.left.particles, 0, 0).affine ==
        right_gradient);

  const auto replay = migrate_timed_markers(a, b, start, end);
  CHECK(replay.left.ids == trial.left.ids);
  CHECK(replay.right.ids == trial.right.ids);
  CHECK(replay.crossings[0].time_seconds == trial.crossings[0].time_seconds);
  CHECK(left.x == std::vector<float>{0.99f, 0.375f});
  CHECK(right.x == std::vector<float>{0.25f, 0.625f});
}

TEST_CASE("Multirate marker ownership at the seam is half open",
          "[split][multirate]") {
  const auto left = endpoint({0.5f});
  const auto right = endpoint({0.25f, 0.5f});
  const std::array<std::uint64_t, 1> left_ids{0};
  const std::array<std::uint64_t, 2> right_ids{1, 2};
  const std::array<float, 1> left_start_x{0.25f};
  const std::array<float, 2> right_start_x{0.5f, 0.75f};
  const auto trial =
      migrate_timed_markers({left, left_ids, left_start_x, left.x},
                            {right, right_ids, right_start_x, right.x}, 1, 2);
  CHECK(trial.left.ids == std::vector<std::uint64_t>{1});
  CHECK(trial.right.ids == std::vector<std::uint64_t>{0, 2});
  REQUIRE(trial.crossings.size() == 2);
  CHECK(trial.crossings[0].time_seconds == 1);
  CHECK(trial.crossings[0].marker.id == 1);
  CHECK(trial.crossings[1].time_seconds == 2);
  CHECK(trial.crossings[1].marker.id == 0);
}

TEST_CASE("Multirate marker migration rejects invalid inputs before publishing",
          "[split][multirate]") {
  auto left = endpoint({0.25f});
  const auto right = endpoint({0.75f});
  const std::array<std::uint64_t, 1> id{0}, other_id{1};
  const MarkerAdvection a{left, id, left.x, left.x};
  const MarkerAdvection b{right, other_id, right.x, right.x};

  CHECK_THROWS_AS(migrate_timed_markers(a, b, 1, 1), std::invalid_argument);
  CHECK_THROWS_AS(migrate_timed_markers(a, {right, {}, right.x, right.x}, 0, 1),
                  std::invalid_argument);
  CHECK_THROWS_AS(migrate_timed_markers(a, {right, id, right.x, right.x}, 0, 1),
                  std::invalid_argument);
  CHECK_THROWS_AS(
      migrate_timed_markers(a, {right, other_id, left.x, right.x}, 0, 1),
      std::invalid_argument);

  left.vx[0] = std::numeric_limits<float>::infinity();
  CHECK_THROWS_AS(migrate_timed_markers(a, b, 0, 1), std::invalid_argument);
  left.vx[0] = 0;
  left.y[0] = -1;
  CHECK_THROWS_AS(migrate_timed_markers(a, b, 0, 1), std::invalid_argument);
}
