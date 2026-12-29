#include "sim/lattice.hpp"
#include "sim/particles.hpp"
#include "sim/transform.hpp"

int main() {
  const sim::Lattice3D lattice{4, 4, 4, 0.25f};
  const sim::RigidTransform3D transform = sim::RigidTransform3D::identity();
  return (lattice.size() == 64 && transform.origin[0] == 0.0f) ? 0 : 1;
}
