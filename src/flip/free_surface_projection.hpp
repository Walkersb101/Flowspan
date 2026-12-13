#pragma once

#include "flip/simulation.hpp"

namespace flip::free_surface {

inline constexpr int max_sweeps = 256;
inline constexpr int residual_interval = 8;
inline constexpr float absolute_tolerance = 1e-4f;
inline constexpr float relative_tolerance = 1e-5f;

inline float divergence(const sim::StaggeredFaces &velocity, int i, int j,
                        int k) {
  return (velocity.u(i + 1, j, k) - velocity.u(i, j, k) +
          velocity.v(i, j + 1, k) - velocity.v(i, j, k) +
          velocity.w(i, j, k + 1) - velocity.w(i, j, k)) /
         MacGrid::spacing;
}

inline auto correction_factors(int active_count) {
  constexpr int n = MacGrid::resolution;
  const float relaxation = active_count <= n * n * n / 4 ? 1.75f : 1.9f;
  std::array<float, 7> correction{};
  for (int diagonal = 1; diagonal <= 6; ++diagonal)
    correction[diagonal] = relaxation / diagonal;
  return correction;
}

inline float pressure_error(const std::vector<float> &p, int cell,
                            const std::array<int, 6> &neighbors, float source) {
  const auto &[left, right, bottom, top, back, front] = neighbors;
  const float center = p[cell];
  const float sum = (p[left] - center) + (p[right] - center) +
                    (p[bottom] - center) + (p[top] - center) +
                    (p[back] - center) + (p[front] - center);
  return sum - source;
}

}  // namespace flip::free_surface
