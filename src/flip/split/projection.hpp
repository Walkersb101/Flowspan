#pragma once

#include <array>
#include <span>
#include <vector>

#include "flip/plic.hpp"
#include "geometry.hpp"
#include "sync/step_exchange.hpp"

namespace flip::split_detail {

struct ProjectionResult {
  int exchanges = 0;
  double volume = 0, impulse = 0;
};

class LocalProjection {
 public:
  LocalProjection(MacGrid &grid, bool left,
                  TransferMode transfer = TransferMode::flip,
                  std::span<const PlicPlane> planes = {});

  ProjectionResult solve(float dt, sim::sync::StepExchange &exchange);

  double max_divergence() const;

 private:
  struct CellEquation {
    std::array<int, 6> neighbor;
    std::array<double, 6> inverse_mass;
    double diagonal;
    double inverse_diagonal;
  };

  void exchange_seam(std::vector<double> &values,
                     sim::sync::StepExchange &exchange);
  double combine(double local, double peer) const;
  void apply_velocity_correction(const std::vector<double> &q);

  MacGrid &grid;
  bool left_side;
  TransferMode transfer_mode;
  std::span<const PlicPlane> plic_planes;
  int n, half;
  float h;
  int begin, end, seam_cell, ghost_cell, seam_face;
  std::vector<std::array<int, 3>> wet;
  std::vector<CellEquation> equations;
  std::vector<double> rhs;
  std::vector<int> owned_seam, ghost_seam;
  std::vector<int> seam_local_index, seam_ghost_index;
  int sentinel = 0;
  std::vector<double> outgoing, incoming;
};

}  // namespace flip::split_detail
