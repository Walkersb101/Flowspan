#pragma once

#include <array>
#include <cmath>

#include "flip/simulation.hpp"
#include "sim/transform.hpp"

namespace flip::test {

// Total specific mechanical energy (sum over markers of 0.5*|v|^2 - g·x_world,
// in m^2/s^2) for a particle cloud in a rigid-transformed domain.
inline double specific_mechanical_energy(const Particles &particles,
                                         const sim::RigidTransform3D &transform,
                                         std::array<float, 3> world_gravity = {
                                             0.0f, -9.81f, 0.0f}) {
  double total = 0.0;
  for (std::size_t p = 0; p < particles.size(); ++p) {
    const auto world_pos = transform.point_to_world(
        {particles.x[p], particles.y[p], particles.z[p]});
    const double ke = 0.5 * (double(particles.vx[p]) * particles.vx[p] +
                             double(particles.vy[p]) * particles.vy[p] +
                             double(particles.vz[p]) * particles.vz[p]);
    const double pe = -(double(world_gravity[0]) * world_pos[0] +
                        double(world_gravity[1]) * world_pos[1] +
                        double(world_gravity[2]) * world_pos[2]);
    total += ke + pe;
  }
  return total;
}

}  // namespace flip::test
