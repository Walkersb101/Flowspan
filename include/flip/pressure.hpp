#pragma once

namespace flip {

// The pressure iteration solves for dt * (P / density) / h². The caller
// supplies the positive cell spacing and timestep of that projection.
constexpr float kinematic_pressure_from_scaled(float scaled_pressure,
                                               float spacing, float dt) {
  return (scaled_pressure * (spacing * spacing)) / dt;
}

}  // namespace flip
