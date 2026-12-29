#include "lbm/nested.hpp"
#include "lbm/solver.hpp"

int main() {
  const sim::Lattice3D lattice{4, 4, 4, 0.25f};
  const lbm::LbmUnits units{0.25, 0.01, 1.225, 0.0015, 0.0};
  lbm::LbmSolver solver(lattice, units);
  return solver.diagnostics().fluid_cells > 0 ? 0 : 1;
}
