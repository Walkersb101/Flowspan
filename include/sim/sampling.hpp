#pragma once

#include <algorithm>
#include <cassert>

namespace sim {

struct AxisStencil {
    int lower;
    float fraction;
};

// Coordinate is in sample-index units. The two-point stencil stays in bounds at both walls.
inline AxisStencil clamped_axis(float coordinate, int samples) {
    assert(samples >= 2);
    coordinate = std::clamp(coordinate, 0.0f, float(samples - 1));
    const int lower = std::min(int(coordinate), samples - 2);
    return {lower, coordinate - lower};
}

// Keep the sample pointer fixed across particles to enable vectorized indexed loads.
inline float trilinear(const float *samples, int base, int row, int plane,
                       float x, float y, float z) {
    const auto mix = [](float a, float b, float t) { return a + (b - a) * t; };
    const auto line = [&](int index) { return mix(samples[index], samples[index + 1], x); };
    const float lower = mix(line(base), line(base + row), y);
    const float upper = mix(line(base + plane), line(base + plane + row), y);
    return mix(lower, upper, z);
}

} // namespace sim
