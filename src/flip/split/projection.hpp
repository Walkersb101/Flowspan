#pragma once

#include "flip/pressure_batch.hpp"
#include "geometry.hpp"
#include "sync/step_exchange.hpp"

namespace flip::split_detail {

constexpr int color_steps = 2 * pressure_batch;
constexpr int pressure_width = half + color_steps;

struct ProjectionResult {
  int exchanges = 0;
  double volume = 0, impulse = 0;
};

class LocalProjection {
 public:
  LocalProjection(MacGrid &grid, bool left,
                  std::vector<float> &scaled_pressure_scratch);

  ProjectionResult solve(float dt, sim::sync::StepExchange &exchange);

  double max_divergence() const;

 private:
  struct Stencil {
    int cell, diagonal;
    std::array<int, 6> neighbors;
  };

  static float residual_max(float maximum, float value);

  static int index(int i, int j, int k);

  bool wet(int cell) const;

  float error(const Stencil &stencil) const;

  int color(int i, int j, int k) const;

  Stencil make_stencil(int i, int j, int k, int cell) const;

  int prepare_pressure_halo(sim::sync::StepExchange &exchange);

  void exchange_samples(std::vector<float> &field,
                        const std::vector<int> &owned,
                        const std::vector<int> &ghost,
                        sim::sync::StepExchange &exchange);

  void apply_velocity_correction();

  MacGrid &grid;
  bool left_side;
  int begin, end, seam_cell, ghost_cell, grid_offset;
  // Scaled kinematic pressure dt * (P / density) / h², with fixed source and
  // masks for the lifetime of this timestep's projection.
  std::vector<float> wide_source;
  std::vector<CellType> wide_masks;
  std::vector<float> &scaled_pressure, &source;
  std::vector<CellType> &masks;
  float initial_residual = 0;
  std::array<std::vector<Stencil>, 2> active;
  std::array<std::array<std::vector<Stencil>, 2>, color_steps - 1> ghost_active;
  std::vector<int> owned_pressure, ghost_pressure;
  std::vector<float> outgoing, incoming;
};

}  // namespace flip::split_detail
