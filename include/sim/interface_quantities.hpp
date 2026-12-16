#pragma once

#include <array>

namespace sim {

// All participants comparing pressure differences use the same datum.
struct PressureReference {
  double absolute_pa;
};

// Constant-density kinematic pressure must use the same datum as the output.
constexpr double pressure_difference_pa(double kinematic_pressure_m2_s2,
                                        double density_kg_m3) {
  return kinematic_pressure_m2_s2 * density_kg_m3;
}

struct PressureSample {
  double time_seconds;
  std::array<double, 3> position_m;
  double pressure_difference_pa;
  PressureReference reference;
};

// Amounts accumulated over [start_seconds, end_seconds]. Positive transport
// is measured along the agreed interface normal. Pressure impulse acts on
// the receiving side. Neither momentum term includes the other.
struct InterfaceTransfer {
  double start_seconds;
  double end_seconds;
  double volume_m3;
  std::array<double, 3> advected_momentum_kg_m_s;
  std::array<double, 3> pressure_impulse_n_s;
};

}  // namespace sim
