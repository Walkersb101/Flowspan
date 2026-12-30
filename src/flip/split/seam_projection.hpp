#pragma once

#include <span>
#include <vector>

#include "flip/plic.hpp"
#include "geometry.hpp"

namespace flip::split_detail {

struct SeamProjectionResult {
  bool converged = false;
  bool sealed = false;
  double max_divergence = 0;
  // One-sided kinematic pressure reconstructed at the seam.
  std::vector<float> specific_pressure;
  std::vector<bool> wet;
};

// Prescribes the interval-average seam velocity in the positive x direction.
// The seam arrays are ordered with y fastest. Each closed wet component has
// its own zero-mean gauge, which the coupling driver must account for.
SeamProjectionResult project_with_seam_velocity(
    MacGrid &grid, bool left, float dt, std::span<const float> seam_velocity,
    double reference_mass = 1., bool warm_start = false,
    TransferMode transfer = TransferMode::flip,
    std::span<const PlicPlane> planes = {});

}  // namespace flip::split_detail
