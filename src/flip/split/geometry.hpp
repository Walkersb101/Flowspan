#pragma once

#include <stdexcept>

#include "flip/simulation.hpp"

namespace flip::split_detail {

constexpr int halo = 2;
constexpr float seam_x = 0.5f;

inline int validate_resolution(int resolution) {
  if (resolution < 8 || resolution % 2 != 0)
    throw std::invalid_argument(
        "Grid resolution must be an even integer at least 8");
  return resolution;
}

inline sim::Lattice3D local_lattice(bool left, int resolution) {
  validate_resolution(resolution);
  const int half = resolution / 2;
  const int width = half + halo;
  const float h = 1.0f / resolution;
  return {width,
          resolution,
          resolution,
          h,
          {left ? 0.0f : seam_x - halo * h, 0.0f, 0.0f}};
}

}  // namespace flip::split_detail
