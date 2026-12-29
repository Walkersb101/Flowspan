#include "flip/chimera.hpp"
#include "flip/simulation.hpp"

int main() {
  const sim::Lattice3D lattice{4, 4, 4, 0.25f};
  flip::Simulation sim(lattice);
  return sim.particles.size() == 0 ? 0 : 1;
}
