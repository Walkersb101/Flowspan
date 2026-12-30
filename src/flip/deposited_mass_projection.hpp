#pragma once

#include <span>

#include "flip/plic.hpp"
#include "flip/simulation.hpp"

namespace flip {

enum class PressureDensity { deposited, uniform };

constexpr PressureDensity pressure_density(TransferMode transfer) {
  return transfer == TransferMode::apic ? PressureDensity::uniform
                                        : PressureDensity::deposited;
}

inline constexpr double projection_tolerance = 2.5e-5;
inline constexpr int projection_max_iterations = 2048;
inline constexpr double ghost_fluid_theta_min = 0.1;

// Optional Dirichlet kinematic pressure (m^2/s^2) on an outer boundary face.
// `distance_m` is the physical distance (m) from the adjacent receiver cell
// center to the boundary pressure sample point; 0.0f defaults to cell spacing.
struct BoundaryPressureBC {
  int axis = 0;  // 0 = u, 1 = v, 2 = w
  int i = 0;
  int j = 0;
  int k = 0;
  float pressure = 0.0f;
  float distance_m = 0.0f;
};

// Prescribed normal velocities at the two x boundaries are read from u.
// The projection updates only faces owned by cells in [begin, end).
// When warm_start is true, grid.pressure supplies an initial kinematic
// pressure guess for the CG solve.
bool project_deposited_mass(
    MacGrid &grid, float dt, int begin, int end, double reference_mass,
    bool warm_start = false,
    std::span<const BoundaryPressureBC> boundary_pressures = {},
    PressureDensity density = PressureDensity::deposited,
    std::span<const PlicPlane> planes = {});
double projection_face_mass(float deposited_weight);
double ghost_fluid_theta(float phi_fluid, float phi_air);

}  // namespace flip
