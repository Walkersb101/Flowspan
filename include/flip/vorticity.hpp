#pragma once

#include "flip/simulation.hpp"

namespace flip {

// Applies Fedkiw et al. (2001) vorticity confinement to interior MAC faces
// adjacent to fluid cells:
//   omega = curl(u_c)
//   eta   = grad(|omega|)
//   N     = eta / (|eta| + eps)
//   f     = strength * h * (N x omega)
//   u    += dt * f_face
//
// Reads grid.velocity and grid.cell_types; updates interior fluid-adjacent
// faces of grid.velocity in place while leaving domain wall faces unchanged.
//
// Units:
//   dt       - positive time step [s]
//   strength - non-negative confinement coefficient [s^-1] (0 is a no-op)
void apply_vorticity_confinement(MacGrid &grid, float dt, float strength);

}  // namespace flip
