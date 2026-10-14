#include "flip/simulation.hpp"

#include <algorithm>
#include <chrono>
#include <iostream>
#include <omp.h>
#include <ranges>

int main() {
    flip::Simulation simulation;
    constexpr int steps = 240;
    constexpr float dt = 1.0f / 120.0f;
    const auto start = std::chrono::steady_clock::now();
    std::ranges::for_each(std::views::repeat(dt, steps), [&](float dt) { simulation.step(dt); });
    const auto elapsed =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
    std::cout << simulation.particles.size() << " particles, " << steps << " steps, "
              << omp_get_max_threads() << " max threads, " << elapsed / steps << " ms/step\n";
}
