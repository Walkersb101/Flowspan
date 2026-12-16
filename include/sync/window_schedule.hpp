#pragma once

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>

namespace sim::sync {

struct TimeInterval {
  double start_seconds;
  double end_seconds;

  double duration_seconds() const { return end_seconds - start_seconds; }
};

// Touching boundaries have zero duration, so they contribute no transfer.
inline std::optional<TimeInterval> intersect(TimeInterval a, TimeInterval b) {
  TimeInterval overlap{std::max(a.start_seconds, b.start_seconds),
                       std::min(a.end_seconds, b.end_seconds)};
  if (!(overlap.start_seconds < overlap.end_seconds)) return std::nullopt;
  return overlap;
}

// Each participant partitions the same window independently. Intersections
// can be used as quadrature intervals without imposing a common step count.
class WindowSchedule {
 public:
  WindowSchedule(double start_seconds, double end_seconds,
                 double max_step_seconds)
      : window{start_seconds, end_seconds} {
    if (!std::isfinite(start_seconds) || !std::isfinite(end_seconds) ||
        !std::isfinite(window.duration_seconds()) ||
        !(start_seconds < end_seconds) || !std::isfinite(max_step_seconds) ||
        !(max_step_seconds > 0))
      throw std::invalid_argument("Invalid coupling window or step limit");
    const double count =
        std::max(1.0, std::ceil(window.duration_seconds() / max_step_seconds));
    if (!(count < double(SIZE_MAX)))
      throw std::length_error("Too many coupling steps");
    steps = static_cast<std::size_t>(count);
  }

  std::size_t size() const { return steps; }

  TimeInterval operator[](std::size_t step) const {
    assert(step < steps);
    const TimeInterval result{boundary(step), boundary(step + 1)};
    if (!(result.start_seconds < result.end_seconds))
      throw std::length_error("Coupling step cannot advance the clock");
    return result;
  }

 private:
  double boundary(std::size_t step) const {
    // Compute from the original interval to avoid accumulated time drift.
    return std::lerp(window.start_seconds, window.end_seconds,
                     double(step) / double(steps));
  }

  TimeInterval window;
  std::size_t steps;
};

}  // namespace sim::sync
