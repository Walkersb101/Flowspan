#include <omp.h>

#include <chrono>
#include <iostream>

#include "flip/simulation.hpp"
#include "sim/scene_config.hpp"
#include "sync/time_coordinator.hpp"

int main() {
  const auto cfg = sim::SceneConfig::default_dam_break();
  cfg.validate();
  const auto &domain = cfg.fluid_domains.front();
  flip::Simulation simulation(domain.lattice);
  simulation.gravity = domain.transform.vector_to_local(cfg.gravity_ms2);
  simulation.transfer_mode =
      domain.use_apic ? flip::TransferMode::apic : flip::TransferMode::flip;
  simulation.flip_ratio = domain.flip_ratio;
  simulation.vorticity_confinement = domain.vorticity_confinement;
  simulation.reset();

  const double step_dt = double(cfg.frame_dt_s) / domain.substeps_per_window;
  sim::sync::TimeCoordinator coordinator;
  coordinator.add_participant({
      .name = domain.name,
      .fixed_step = true,
      .fixed_dt_s = step_dt,
      .max_substeps = domain.substeps_per_window,
  });
  double time_s = 0.0;
  const auto start = std::chrono::steady_clock::now();
  for (int frame = 0; frame < cfg.total_frames; ++frame) {
    const auto plan = coordinator.plan_window(time_s, cfg.frame_dt_s, {{}});
    const auto &water = plan.participants.front();
    for (int step = 0; step < water.substeps; ++step)
      simulation.step(static_cast<float>(water.step_dt_s));
    time_s = plan.window.end_seconds;
  }
  const auto end = std::chrono::steady_clock::now();
  const std::chrono::duration<double, std::milli> elapsed = end - start;
  const auto steps =
      static_cast<long long>(cfg.total_frames) * domain.substeps_per_window;
  std::cout << simulation.particles.size() << " particles, " << steps
            << " steps, " << omp_get_max_threads() << " max threads, "
            << elapsed.count() / steps << " ms/step\n";
}
