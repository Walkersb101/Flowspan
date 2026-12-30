#include "seam_projection.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "../deposited_mass_projection.hpp"

namespace flip::split_detail {

SeamProjectionResult project_with_seam_velocity(
    MacGrid &grid, bool left, float dt, std::span<const float> seam_velocity,
    double reference_mass, bool warm_start, TransferMode transfer,
    std::span<const PlicPlane> planes) {
  const int n = grid.cells.ny;
  const int half = n / 2;
  const float h = grid.cells.spacing;
  const std::size_t seam_size = std::size_t(n) * n;
  if (!(dt > 0 && std::isfinite(dt)) || seam_velocity.size() != seam_size ||
      !std::ranges::all_of(seam_velocity,
                           [](float u) { return std::isfinite(u); }) ||
      !(reference_mass > 0 && std::isfinite(reference_mass)))
    throw std::invalid_argument("Invalid seam pressure boundary data");

  const int seam = left || grid.cells.nx == n ? half : halo;
  const int begin = left ? 0 : seam;
  const int end = begin + half;
  if (n < 8 || n % 2 != 0 || grid.cells.nx < end || grid.cells.nx <= seam ||
      grid.cells.nz != n || grid.cells.spacing != 1.0f / n)
    throw std::invalid_argument("Invalid seam projection grid");

  auto &u = grid.velocity.u;
  std::vector<float> tentative_seam(seam_size);
  for (int k = 0; k < n; ++k)
    for (int j = 0; j < n; ++j) {
      const int face = k * n + j;
      tentative_seam[face] = u(seam, j, k);
      u(seam, j, k) = seam_velocity[face];
    }

  SeamProjectionResult result;
  result.specific_pressure.assign(seam_size, 0.0f);
  result.wet.assign(seam_size, false);
  result.sealed = true;
  for (int k = 0; k < n && result.sealed; ++k)
    for (int j = 0; j < n && result.sealed; ++j)
      for (int i = begin; i < end && result.sealed; ++i)
        result.sealed =
            grid.cell_types[grid.cells.index(i, j, k)] == CellType::fluid;
  const auto density = pressure_density(transfer);
  if (!project_deposited_mass(grid, dt, begin, end, reference_mass, warm_start,
                              {}, density, planes))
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
      const int neighbor = left ? seam : seam - 1;
      const auto other = grid.cells.index(neighbor, j, k);
      const bool other_wet = grid.cell_types[other] == CellType::fluid;
      double distance_fraction = 1.0;
      if (result.wet[face] != other_wet) {
        if (!planes.empty()) {
          constexpr double plic_theta_min = 0.2;
          const auto own_idx = grid.cells.index(cell, j, k);
          const int dir = left ? 1 : -1;
          distance_fraction =
              result.wet[face]
                  ? plic_face_theta(
                        planes[own_idx], grid.volume_fraction.values[own_idx],
                        planes[other], grid.volume_fraction.values[other], 0,
                        dir, plic_theta_min)
                  : plic_face_theta(
                        planes[other], grid.volume_fraction.values[other],
                        planes[own_idx], grid.volume_fraction.values[own_idx],
                        0, -dir, plic_theta_min);
        } else {
          const float own_phi = grid.phi(cell, j, k);
          const float other_phi = grid.phi.values[other];
          distance_fraction = result.wet[face]
                                  ? ghost_fluid_theta(own_phi, other_phi)
                                  : ghost_fluid_theta(other_phi, own_phi);
        }
      }
      // Share the total face resistance equally between the two traces.
      // At a wet-air face, use the same distance to atmospheric pressure
      // as the unsplit pressure stencil.
      const double mass = density == PressureDensity::uniform
                              ? 1.0
                              : projection_face_mass(grid.weight.u(seam, j, k));
      const double jump = (left ? 1. : -1.) *
                          (double(tentative_seam[face]) - seam_velocity[face]) *
                          (h * distance_fraction * mass) /
                          (2 * dt * reference_mass);
      result.specific_pressure[face] =
          static_cast<float>(grid.pressure(cell, j, k) + jump);
    }
  result.converged = true;
  return result;
}

}  // namespace flip::split_detail
