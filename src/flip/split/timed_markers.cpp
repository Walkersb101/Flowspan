#include "timed_markers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <utility>

#include "geometry.hpp"

namespace flip::split_detail {

namespace {

void validate_shape(const MarkerAdvection &step) {
  step.particles.validate();
  const auto count = step.particles.size();
  if (step.ids.size() != count || step.start_x.size() != count ||
      step.advected_x.size() != count)
    throw std::invalid_argument("Inconsistent timed marker advection columns");
}

std::size_t count_left(const Particles &particles) {
  return std::ranges::count_if(particles.x, [](float x) { return x < seam_x; });
}

}  // namespace

TimedMigration migrate_timed_markers(MarkerAdvection left,
                                     MarkerAdvection right,
                                     double start_seconds, double end_seconds) {
  if (!std::isfinite(start_seconds) || !std::isfinite(end_seconds) ||
      end_seconds <= start_seconds)
    throw std::invalid_argument("Invalid timed marker advection interval");
  validate_shape(left);
  validate_shape(right);

  TimedMigration result;
  const auto left_count =
      count_left(left.particles) + count_left(right.particles);
  result.left.particles.resize(left_count);
  result.right.particles.resize(left.ids.size() + right.ids.size() -
                                left_count);
  std::array<std::size_t, 2> read{}, write{};
  const std::array<MarkerAdvection, 2> steps{left, right};
  const std::array<MarkerMigration *, 2> destinations{&result.left,
                                                      &result.right};
  for (auto *destination : destinations)
    destination->ids.reserve(destination->particles.size());

  // Merge the donor ID streams, preserving the deposition order in each
  // receiver even when both sides send markers in the same interval.
  while (read[0] < left.ids.size() || read[1] < right.ids.size()) {
    if (read[0] < left.ids.size() && read[1] < right.ids.size() &&
        left.ids[read[0]] == right.ids[read[1]])
      throw std::invalid_argument("Duplicate marker ID across domains");
    const bool from_left =
        read[1] == right.ids.size() ||
        (read[0] < left.ids.size() && left.ids[read[0]] < right.ids[read[1]]);
    const auto donor = from_left ? 0 : 1;
    const auto &step = steps[donor];
    const auto i = read[donor]++;
    const auto &p = step.particles;
    const Marker marker{step.ids[i], p.x[i],  p.y[i], p.z[i],
                        p.vx[i],     p.vy[i], p.vz[i]};
    const float start_x = step.start_x[i];
    const float end_x = step.advected_x[i];

    for (float coordinate : {marker.x, marker.y, marker.z, start_x})
      if (!(coordinate >= 0 && coordinate <= 1))
        throw std::invalid_argument("Invalid marker position");
    const bool to_left = marker.x < seam_x;
    if ((start_x < seam_x) != from_left || (end_x < seam_x) != to_left ||
        !std::isfinite(end_x) || !std::isfinite(marker.vx) ||
        !std::isfinite(marker.vy) || !std::isfinite(marker.vz) ||
        (i > 0 && step.ids[i - 1] >= marker.id))
      throw std::invalid_argument("Invalid marker trajectory or ID order");

    if (to_left != from_left) {
      const double fraction =
          (double(seam_x) - start_x) / (double(end_x) - start_x);
      result.crossings.push_back(
          {std::lerp(start_seconds, end_seconds, fraction), marker, to_left});
    }

    const auto receiver = to_left ? 0 : 1;
    auto &destination = *destinations[receiver];
    const auto j = write[receiver]++;
    destination.ids.push_back(marker.id);
    auto &q = destination.particles;
    q.x[j] = marker.x;
    q.y[j] = marker.y;
    q.z[j] = marker.z;
    q.vx[j] = marker.vx;
    q.vy[j] = marker.vy;
    q.vz[j] = marker.vz;
  }

  std::ranges::sort(result.crossings, {}, [](const TimedCrossing &crossing) {
    return std::pair{crossing.time_seconds, crossing.marker.id};
  });
  return result;
}

}  // namespace flip::split_detail
