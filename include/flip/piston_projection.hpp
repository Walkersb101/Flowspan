#pragma once

#include "sim/lattice.hpp"

namespace flip {

struct PistonBoundary {
  double position_m;
  double velocity_m_per_s;
  double outlet_position_m;
  double outlet_pressure_pa;
  double density_kg_per_m3 = 1;
};

struct PistonProjectionResult {
  double force_x_newtons;
  double max_relative_normal_speed_m_per_s;
  double relative_volume_flux_m3_per_s;
};

// Fully wetted rectangular chamber with slip side walls. The logical MAC
// lattice has physical spacing h in y and z and spans [position, outlet] in x.
// Velocities are in the world frame. The outlet pressure is imposed at the
// face, half a cell from the last pressure sample. The piston force is the
// pressure traction on the left wall, approximated using the adjacent cells.
PistonProjectionResult project_piston_chamber(double dt_seconds,
                                              const PistonBoundary &boundary,
                                              sim::StaggeredFaces &velocity,
                                              sim::Field3D &pressure,
                                              sim::Field3D &divergence);

}  // namespace flip
