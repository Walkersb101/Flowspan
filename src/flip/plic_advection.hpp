#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "sim/lattice.hpp"

namespace flip::plic_detail {

inline double max_face_cfl(const sim::StaggeredFaces &velocity, double dt,
                           double spacing) {
  double max_cfl = 0.0;
  for (const auto *face : {&velocity.u, &velocity.v, &velocity.w})
    for (float v : face->values)
      max_cfl = std::max(max_cfl, std::abs(double(v)) * dt / spacing);
  return max_cfl;
}

inline int substep_count(double max_cfl) {
  constexpr double max_substep_cfl = 0.25;
  const double count = std::ceil(max_cfl / max_substep_cfl);
  if (count > std::numeric_limits<int>::max())
    throw std::runtime_error("PLIC face CFL requires too many substeps");
  return std::max(1, static_cast<int>(count));
}

}  // namespace flip::plic_detail
