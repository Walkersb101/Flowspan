#pragma once

namespace flip {

struct MacGrid;

// Save the velocity after each caller applies its pre-force boundary data.
// The saved field is used for FLIP increments and by the multirate donor.
void save_pre_force_velocity(MacGrid &grid);

}  // namespace flip
