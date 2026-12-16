#include "sync/window_schedule.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <limits>

using sim::sync::intersect;
using sim::sync::WindowSchedule;

TEST_CASE("Coupling step intersections cover independent schedules", "[sync]") {
  const WindowSchedule left(10, 11, 0.6);
  const WindowSchedule right(10, 11, 0.4);
  REQUIRE(left.size() == 2);
  REQUIRE(right.size() == 3);
  CHECK(left[0].start_seconds == right[0].start_seconds);
  CHECK(left[1].end_seconds == right[2].end_seconds);
  CHECK(left[0].end_seconds == left[1].start_seconds);

  for (std::size_t i = 0; i < left.size(); ++i) {
    double total = 0;
    for (std::size_t j = 0; j < right.size(); ++j)
      if (const auto overlap = intersect(left[i], right[j]))
        total += overlap->duration_seconds();
    CHECK(total == Catch::Approx(left[i].duration_seconds()));
  }
  CHECK_FALSE(intersect(left[0], left[1]));
}

TEST_CASE("Coupling schedules require representable advancing substeps",
          "[sync]") {
  CHECK_THROWS_AS(WindowSchedule(1, 1, 1), std::invalid_argument);
  CHECK_THROWS_AS(WindowSchedule(0, 1, 0), std::invalid_argument);
  CHECK_THROWS_AS(WindowSchedule(0, INFINITY, 1), std::invalid_argument);
  CHECK_THROWS_AS(WindowSchedule(0, 1, INFINITY), std::invalid_argument);
  CHECK_THROWS_AS(WindowSchedule(0, 1, std::numeric_limits<double>::min()),
                  std::length_error);
  const double end = std::nextafter(1.0, 2.0);
  const WindowSchedule unrepresentable(1, end, (end - 1) / 2);
  CHECK_THROWS_AS(unrepresentable[0], std::length_error);
}
