#pragma once

#include <cmath>

namespace flip {

// A reference FLIP weight describes velocity retention over 1/240 s.
// Compose retention over substeps so refinement preserves the damping rate.
inline float timestep_flip_ratio(float reference_ratio, float dt) {
  constexpr float reference_steps_per_second = 240;
  return std::pow(reference_ratio, dt * reference_steps_per_second);
}

}  // namespace flip
