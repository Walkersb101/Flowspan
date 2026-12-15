#include <omp.h>

#include <chrono>
#include <iostream>

#include "flip/simulation.hpp"
#include "sync/time_window.hpp"

int main() {
  flip::Simulation simulation;
  constexpr int steps = 240;
  constexpr float dt = 1.0f / 120.0f;
  const auto start = std::chrono::steady_clock::now();
  sim::advance_window({steps * double(dt)}, dt, [&](double local_dt) {
    simulation.step(static_cast<float>(local_dt));
    return true;
  });
  const auto end = std::chrono::steady_clock::now();
  const std::chrono::duration<double, std::milli> elapsed = end - start;
  std::cout << simulation.particles.size() << " particles, " << steps
            << " steps, " << omp_get_max_threads() << " max threads, "
            << elapsed.count() / steps << " ms/step\n";
}
