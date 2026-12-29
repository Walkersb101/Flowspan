#include "sph/solver.hpp"

int main() {
  sph::SphSolver solver;
  return solver.particles.size() == 0 ? 0 : 1;
}
