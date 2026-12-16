#include "seam_projection.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "../deposited_mass_projection.hpp"

namespace flip::split_detail {

SeamProjectionResult project_with_seam_velocity(
    MacGrid &grid, bool left, float dt, std::span<const float> seam_velocity,
    double reference_mass, bool warm_start) {
  if (!(dt > 0 && std::isfinite(dt)) || seam_velocity.size() != n * n ||
      !std::ranges::all_of(seam_velocity,
                           [](float u) { return std::isfinite(u); }) ||
      !(reference_mass > 0 && std::isfinite(reference_mass)))
    throw std::invalid_argument("Invalid seam pressure boundary data");

  const int seam = left || grid.cells.nx == n ? half : halo;
  const int begin = left ? 0 : seam;
  const int end = begin + half;
  if (grid.cells.nx < end || grid.cells.ny != n || grid.cells.nz != n ||
      grid.cells.spacing != h)
    throw std::invalid_argument("Invalid seam projection grid");

  auto &u = grid.velocity.u;
  std::array<float, n * n> tentative_seam;
  for (int k = 0; k < n; ++k)
    for (int j = 0; j < n; ++j) {
      const int face = k * n + j;
      tentative_seam[face] = u(seam, j, k);
      u(seam, j, k) = seam_velocity[face];
    }

  SeamProjectionResult result;
  result.sealed = true;
  for (int k = 0; k < n && result.sealed; ++k)
    for (int j = 0; j < n && result.sealed; ++j)
      for (int i = begin; i < end && result.sealed; ++i)
        result.sealed =
            grid.cell_types[grid.cells.index(i, j, k)] == CellType::fluid;
  if (!project_deposited_mass(grid, dt, begin, end, reference_mass, warm_start))
    return result;
  for (float divergence : grid.divergence.values)
    result.max_divergence =
        std::max(result.max_divergence, std::abs(double(divergence)));

  const int cell = left ? seam - 1 : seam;
  for (int k = 0; k < n; ++k)
    for (int j = 0; j < n; ++j) {
      const int face = k * n + j;
      result.wet[face] =
          grid.cell_types[grid.cells.index(cell, j, k)] == CellType::fluid;
      // Each half-cell contributes half of the face resistance. An air
      // center has zero pressure, with the same half-cell reconstruction.
      const double mass = projection_face_mass(grid.weight.u(seam, j, k));
      const double jump = (left ? 1. : -1.) *
                          (double(tentative_seam[face]) - seam_velocity[face]) *
                          (h * mass) / (2 * dt * reference_mass);
      result.specific_pressure[face] =
          static_cast<float>(grid.pressure(cell, j, k) + jump);
    }
  result.converged = true;
  return result;
}

}  // namespace flip::split_detail
