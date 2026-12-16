#pragma once

#include "markers.hpp"

namespace flip::split_detail {

struct MarkerAdvection {
  const Particles &particles;  // State after ballistic advection and collision.
  std::span<const std::uint64_t> ids;
  std::span<const float> start_x;
  std::span<const float> advected_x;  // Endpoint before box clamping.
};

struct TimedCrossing {
  double time_seconds;
  Marker marker;  // Delivery state at the end of the advection interval.
  bool to_left;
};

struct TimedMigration {
  MarkerMigration left, right;
  std::vector<TimedCrossing> crossings;
};

// Both sets have already advanced to end_seconds. Transfer ownership without
// advancing again. Returns a trial state, leaving the caller's inputs intact.
TimedMigration migrate_timed_markers(MarkerAdvection left,
                                     MarkerAdvection right,
                                     double start_seconds, double end_seconds);

}  // namespace flip::split_detail
