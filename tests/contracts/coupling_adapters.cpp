#include "coupling/adapters.hpp"

int main() {
  flip::Simulation flip_sim(8);
  const sim::Lattice3D lattice{8, 8, 8, 0.25f};
  const lbm::LbmUnits units{0.25, 0.01, 1.225, 0.0015, 0.0};
  lbm::LbmSolver lbm_solver(lattice, units);
  coupling::LbmFieldAdapter lbm_adapter(lbm_solver);
  coupling::FlipSurfaceAdapter flip_adapter(flip_sim);
  return (lbm_adapter.coupled_solid_count() == 0 &&
          flip_adapter.drag_coefficient() > 0.0f)
             ? 0
             : 1;
}
