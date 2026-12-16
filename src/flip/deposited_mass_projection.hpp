#pragma once

#include "flip/simulation.hpp"

namespace flip {

inline constexpr double projection_tolerance = 2.5e-5;
inline constexpr int projection_max_iterations = 2048;
inline constexpr double ghost_fluid_theta_min = 0.1;

// Prescribed normal velocities at the two x boundaries are read from u.
// The projection updates only faces owned by cells in [begin, end).
// When warm_start is true, grid.pressure supplies an initial kinematic
// pressure guess for the CG solve.
bool project_deposited_mass(MacGrid &grid, float dt, int begin, int end,
                            double reference_mass, bool warm_start = false);
double projection_face_mass(float deposited_weight);
double ghost_fluid_theta(float phi_fluid, float phi_air);

}  // namespace flip
