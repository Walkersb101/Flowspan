#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <stdexcept>
#include <vector>

namespace spray {

struct SprayParticles {
  // World-space center and radius (m), velocity (m/s), and age/lifetime (s).
  std::vector<float> x, y, z, vx, vy, vz, radius, age, lifetime;

 private:
  auto columns() {
    return std::array{&x, &y, &z, &vx, &vy, &vz, &radius, &age, &lifetime};
  }
  auto columns() const {
    return std::array{&x, &y, &z, &vx, &vy, &vz, &radius, &age, &lifetime};
  }

 public:
  std::size_t size() const { return x.size(); }
  bool empty() const { return x.empty(); }
  void clear() {
    for (auto *column : columns()) column->clear();
  }

  void append(std::array<float, 3> position, std::array<float, 3> velocity,
              float radius_m, float lifetime_s, float age_s = 0.0f) {
    validate_lengths();
    const std::array values{position[0], position[1], position[2],
                            velocity[0], velocity[1], velocity[2],
                            radius_m,    age_s,       lifetime_s};
    validate_particle(values);
    // Allocate before adding any values so an allocation failure preserves
    // the common length.
    const auto fields = columns();
    for (auto *column : fields)
      if (column->size() == column->capacity())
        column->reserve(size() + std::max(std::size_t{1}, size() / 2));
    for (std::size_t i = 0; i < fields.size(); ++i)
      fields[i]->push_back(values[i]);
  }

  void validate() const {
    validate_lengths();
    for (std::size_t i = 0; i < size(); ++i)
      validate_particle({x[i], y[i], z[i], vx[i], vy[i], vz[i], radius[i],
                         age[i], lifetime[i]});
  }

  // Stable compaction. The predicate sees the original index of each droplet.
  template <class Predicate>
  void erase_if(Predicate remove) {
    validate_lengths();
    const auto fields = columns();
    std::size_t kept = 0;
    for (std::size_t i = 0; i < size(); ++i) {
      if (remove(i)) continue;
      if (kept != i)
        for (auto *column : fields) (*column)[kept] = (*column)[i];
      ++kept;
    }
    for (auto *column : fields) column->resize(kept);
  }

 private:
  void validate_lengths() const {
    for (const auto *column : columns())
      if (column->size() != size())
        throw std::invalid_argument("Spray arrays must have equal lengths");
  }

  static void validate_particle(const std::array<float, 9> &values) {
    const auto [x, y, z, vx, vy, vz, radius, age, lifetime] = values;
    if (!std::ranges::all_of(values,
                             [](float v) { return std::isfinite(v); }) ||
        radius <= 0.0f || age < 0.0f || lifetime <= 0.0f)
      throw std::invalid_argument("Invalid spray particle");
  }
};

struct SprayOptions {
  std::array<float, 3> gravity_ms2{0.0f, -9.81f, 0.0f};
  float drag_coefficient = 1.5f;  // Inverse meters for quadratic drag.
  std::size_t max_particles = 4000;
  float min_lifetime_s = 0.25f;
  float max_lifetime_s = 0.75f;
  float spawn_speed_threshold_ms = 1.0f;

  void validate() const {
    for (float g : gravity_ms2)
      if (!std::isfinite(g))
        throw std::invalid_argument("Spray gravity must be finite");
    if (!std::isfinite(drag_coefficient) || drag_coefficient < 0.0f ||
        !std::isfinite(min_lifetime_s) || min_lifetime_s <= 0.0f ||
        !std::isfinite(max_lifetime_s) || max_lifetime_s < min_lifetime_s ||
        !std::isfinite(spawn_speed_threshold_ms) ||
        spawn_speed_threshold_ms < 0.0f)
      throw std::invalid_argument("Invalid spray options");
  }
};

// Return false when no active air sample is available. An empty sampler also
// skips drag.
using AirSampler = std::function<bool(std::array<float, 3> position_m,
                                      std::array<float, 3> &velocity_ms)>;

// Physical Schiller-Naumann (1933) sphere drag rate k (1/s) such that
// dv/dt = k * (u_air - v), using standard air (20 C) and water properties.
inline double schiller_naumann_drag_rate(double radius_m, double rel_speed_ms,
                                         double air_density_kg_m3 = 1.225,
                                         double air_viscosity_pa_s = 1.81e-5,
                                         double water_density_kg_m3 = 1000.0) {
  constexpr double kMinRadiusM = 1.0e-6;
  const double r = std::max(radius_m, kMinRadiusM);
  const double tau_p =
      (2.0 * water_density_kg_m3 * r * r) / (9.0 * air_viscosity_pa_s);
  const double re =
      (2.0 * air_density_kg_m3 * r * rel_speed_ms) / air_viscosity_pa_s;
  const double cd_ratio =
      re <= 1000.0 ? (1.0 + 0.15 * std::pow(re, 0.687)) : (0.44 * re / 24.0);
  return cd_ratio / tau_p;
}

inline void advect_spray(SprayParticles &spray, float dt,
                         std::array<float, 3> gravity_ms2, float drag_coeff,
                         const AirSampler &sample_air,
                         std::array<float, 3> box_min,
                         std::array<float, 3> box_max,
                         bool use_schiller_naumann = false) {
  spray.validate();
  if (!std::isfinite(dt) || dt <= 0.0f || !std::isfinite(drag_coeff) ||
      drag_coeff < 0.0f)
    throw std::invalid_argument("Invalid spray timestep or drag coefficient");
  for (std::size_t axis = 0; axis < box_min.size(); ++axis) {
    if (!std::isfinite(gravity_ms2[axis]) || !std::isfinite(box_min[axis]) ||
        !std::isfinite(box_max[axis]) || box_min[axis] > box_max[axis])
      throw std::invalid_argument("Invalid spray gravity or box");
  }

  for (std::size_t i = 0; i < spray.size(); ++i) {
    // An expired droplet has no further interaction with the air or walls.
    const double next_age = double(spray.age[i]) + dt;
    if (next_age >= spray.lifetime[i]) {
      spray.age[i] = spray.lifetime[i];
      continue;
    }

    const std::array position{&spray.x[i], &spray.y[i], &spray.z[i]};
    const std::array velocity{&spray.vx[i], &spray.vy[i], &spray.vz[i]};
    // Apply gravity before the semi-implicit drag solve so steady-state
    // settling velocity satisfies v - u_air = g / k exactly for any dt.
    std::array<double, 3> next_velocity{
        *velocity[0] + double(gravity_ms2[0]) * dt,
        *velocity[1] + double(gravity_ms2[1]) * dt,
        *velocity[2] + double(gravity_ms2[2]) * dt};
    std::array<float, 3> air_velocity{};
    if (drag_coeff > 0.0f && sample_air &&
        sample_air({*position[0], *position[1], *position[2]}, air_velocity)) {
      std::array<double, 3> relative{};
      for (std::size_t axis = 0; axis < relative.size(); ++axis) {
        if (!std::isfinite(air_velocity[axis]))
          throw std::invalid_argument("Spray air velocity must be finite");
        relative[axis] = air_velocity[axis] - next_velocity[axis];
      }
      const double speed = std::hypot(relative[0], relative[1], relative[2]);
      const double factor =
          use_schiller_naumann
              ? schiller_naumann_drag_rate(spray.radius[i], speed) * dt
              : drag_coeff * speed * dt;
      const double alpha = factor / (1.0 + factor);
      for (std::size_t axis = 0; axis < relative.size(); ++axis)
        next_velocity[axis] += alpha * relative[axis];
    }

    std::array<float, 3> next_position{};
    for (std::size_t axis = 0; axis < next_position.size(); ++axis) {
      const double advanced = *position[axis] + next_velocity[axis] * dt;
      const double lower = box_min[axis], upper = box_max[axis];
      next_position[axis] =
          static_cast<float>(std::clamp(advanced, lower, upper));
      // Inelastic box walls cancel only outward normal velocity.
      if ((advanced <= lower && next_velocity[axis] < 0.0) ||
          (advanced >= upper && next_velocity[axis] > 0.0))
        next_velocity[axis] = 0.0;
      if (std::abs(next_velocity[axis]) > std::numeric_limits<float>::max())
        throw std::overflow_error("Spray velocity overflow");
    }
    for (std::size_t axis = 0; axis < next_position.size(); ++axis) {
      *position[axis] = next_position[axis];
      *velocity[axis] = static_cast<float>(next_velocity[axis]);
    }
    spray.age[i] = static_cast<float>(next_age);
  }
  spray.erase_if(
      [&](std::size_t i) { return spray.age[i] >= spray.lifetime[i]; });
}

}  // namespace spray
