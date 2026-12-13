#pragma once

#include "flip/simulation.hpp"

#include <array>
#include <cmath>
#include <numbers>

namespace flip::wave {

inline constexpr int columns = flip::MacGrid::resolution;
inline constexpr double dx = flip::MacGrid::spacing;
inline constexpr int samples = 2 * columns;
inline constexpr double spacing = 1.0 / samples;
inline constexpr float dt = 1.0f / 240;
inline constexpr int steps = 288;
inline constexpr double depth = 0.25;
inline constexpr double crest = dx;
inline constexpr double source = 0.1875;
inline constexpr double gravity = 9.81;
inline constexpr std::array<double, 2> probes{0.375, 0.625};

enum class Case { left, right, rest };

// Cell-centered markers with two samples per cell per axis. Reflect the
// complete initial geometry through x=0.5 for the right-going control's mirror.
inline sim::Particles initial_particles(Case scenario) {
    sim::Particles particles;
    for (int i = 0; i < samples; ++i) {
        const double x = (i + 0.5) * spacing;
        const double distance = (x - source) / 0.125;
        const double rise = scenario == Case::rest || std::abs(distance) >= 1
                                ? 0 : crest * (1 + std::cos(std::numbers::pi * distance)) / 2;
        for (int j = 0; (j + 0.5) * spacing < depth + rise; ++j)
            for (int k = 0; k < samples; ++k) {
                particles.x.push_back(scenario == Case::right ? 1 - x : x);
                particles.y.push_back((j + 0.5) * spacing);
                particles.z.push_back((k + 0.5) * spacing);
            }
    }
    particles.resize(particles.size());
    return particles;
}

} // namespace flip::wave
