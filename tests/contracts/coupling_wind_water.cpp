#include "coupling/wind_water.hpp"

int main() {
  const sim::Lattice3D lattice(8, 8, 8, 0.1f);
  coupling::WindWaterSimulation sim(lattice, 1.0f / 60.0f);
  return sim.flip_dt() > 0.0f ? 0 : 1;
}
