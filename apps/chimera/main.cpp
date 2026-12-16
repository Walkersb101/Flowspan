#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <numbers>

#include "flip/chimera.hpp"

int main(int argc, char **argv) {
  int windows = 40;
  float window_dt = 0.01f;
  if (argc > 1) windows = std::atoi(argv[1]);
  if (argc > 2) window_dt = std::strtof(argv[2], nullptr);

  constexpr float h = 0.05f;
  flip::ChimeraDomainSpec bottom{
      sim::Lattice3D(32, 8, 8, h), sim::RigidTransform3D::identity(),
      2,  // Bottom rectangle runs at 2x timesteps of the top domain.
  };
  const float angle = -std::numbers::pi_v<float> / 4.0f;
  flip::ChimeraDomainSpec top{
      sim::Lattice3D(8, 24, 8, h),
      sim::RigidTransform3D::rotation_z(angle, {1.25f, 0.29f, 0.0f}),
      1,
  };

  flip::ChimeraSimulation chimera(bottom, top);
  chimera.seed_local_block(1, {0.06f, 0.40f, 0.05f}, {0.28f, 0.65f, 0.30f},
                           {8, 16, 8});

  std::cout << "Static Chimera 2:1 multirate (bottom 32x8x8 @ 2x, ramp 8x24x8 "
               "tilted -45 deg @ 1x)\n"
            << "Fringe faces: bottom=" << chimera.fringe_faces(0).size()
            << " top=" << chimera.fringe_faces(1).size()
            << " | initial particles: bottom="
            << chimera.domain(0).particles.size()
            << " top=" << chimera.domain(1).particles.size() << "\n";

  std::size_t total_0_to_1 = 0;
  std::size_t total_1_to_0 = 0;
  for (int w = 1; w <= windows; ++w) {
    const auto stats = chimera.step_window(window_dt);
    total_0_to_1 += stats.markers_transferred[0];
    total_1_to_0 += stats.markers_transferred[1];
    if (w == 1 || w % 10 == 0 || w == windows) {
      std::cout << "window " << std::setw(3) << w
                << " | iters=" << stats.iterations
                << (stats.converged ? " (conv)" : " (max) ")
                << " | dU=" << std::scientific << std::setprecision(2)
                << stats.max_fringe_velocity_change << " | div=("
                << stats.max_abs_divergence[0] << ", "
                << stats.max_abs_divergence[1] << ")"
                << " | particles=(" << chimera.domain(0).particles.size()
                << ", " << chimera.domain(1).particles.size() << ")"
                << " | xfer=(0->1:" << total_0_to_1 << ", 1->0:" << total_1_to_0
                << ")\n";
    }
  }
  return 0;
}
