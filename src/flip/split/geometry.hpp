#pragma once

#include "flip/simulation.hpp"

namespace flip::split_detail {

constexpr int n = MacGrid::resolution;
constexpr int half = n / 2;
constexpr int halo = 2;
constexpr int width = half + halo;
constexpr float h = MacGrid::spacing;
constexpr float seam_x = half * h;
static_assert(n % 2 == 0 && halo < half);

}  // namespace flip::split_detail
