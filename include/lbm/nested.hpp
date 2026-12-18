#pragma once

#include <array>
#include <memory>
#include <vector>

#include "lbm/solver.hpp"
#include "sim/lattice.hpp"

namespace lbm {

// Recursive axis-aligned 2:1 multi-level nested D3Q19 LBM grid using acoustic
// scaling (dx_L = dx_0 / 2^L, dt_L = dt_0 / 2^L, constant dx / dt).
//
// Level 0 is the coarsest base lattice. Requesting a 2^k:1 refinement region
// automatically creates intermediate 2:1 step-down levels padded by
// buffer_cells parent cells around each finer child so every parent cell
// contains exactly 2x2x2 child cells.
class LbmNestedGrid {
 public:
  explicit LbmNestedGrid(sim::Lattice3D base_lattice, LbmUnits base_units = {});

  // Adds a nested refinement region covering [world_min, world_max] at the
  // requested power-of-two refinement_factor (2, 4, 8, ...). Automatically
  // constructs intermediate 2:1 step-down levels padded by buffer_cells parent
  // cells (clamped to parent interior). Returns the level index of the finest
  // created level.
  int add_refinement_region(std::array<float, 3> world_min,
                            std::array<float, 3> world_max,
                            int refinement_factor, int buffer_cells = 2);

  // Resets all levels to equilibrium at (rho_lb, u_ms).
  void reset(double rho_lb = 1.0, std::array<double, 3> u_ms = {0.0, 0.0, 0.0});

  // Marks all cells whose centers lie within [world_min, world_max] as solid
  // across every level in the hierarchy.
  void set_solid_box(std::array<float, 3> world_min,
                     std::array<float, 3> world_max,
                     std::array<double, 3> wall_velocity_ms = {0.0, 0.0, 0.0});

  // Advances one base-level timestep via a recursive W-cycle (2 substeps per
  // refinement level, regularized coarse-to-fine prolongation on child outer
  // boundary shells, and 2x2x2 volume-averaged fine-to-coarse restriction on
  // covered parent interior cells).
  void step(std::array<double, 3> body_accel_ms2 = {0.0, 0.0, 0.0});

  // Dynamically rescales the base-level timestep to new_base_dt_s and every
  // nested level to new_base_dt_s / 2^depth, preserving physical fields.
  void rescale_dt(double new_base_dt_s);

  int level_count() const { return static_cast<int>(levels_.size()); }
  LbmSolver &level(int idx);
  const LbmSolver &level(int idx) const;
  int level_depth(int idx) const;
  int level_parent(int idx) const;
  std::array<int, 3> level_parent_min(int idx) const;
  std::array<int, 3> level_parent_max(int idx) const;

  // Samples physical velocity (m/s) at world position pos using trilinear
  // interpolation on the finest level containing pos.
  std::array<double, 3> sample_world_velocity(std::array<float, 3> pos) const;

  // Aggregates diagnostics across all levels (global max speed, volume-weighted
  // mass and kinetic energy in base-level lattice units, and total fluid
  // cells).
  LbmDiagnostics diagnostics() const;

 private:
  struct LevelNode {
    std::unique_ptr<LbmSolver> solver;
    int depth = 0;
    int parent_index = -1;
    // Half-open parent cell range [parent_min, parent_max) covered by this
    // child. Every parent cell in this range maps to exactly 2x2x2 child cells.
    std::array<int, 3> parent_min{0, 0, 0};
    std::array<int, 3> parent_max{0, 0, 0};
    std::vector<int> children;
  };

  void validate_level_index(int idx) const;
  int add_child_level(int parent_idx, std::array<float, 3> world_min,
                      std::array<float, 3> world_max);
  void step_level(int level_idx, std::array<double, 3> body_accel_ms2);
  void prolongate_boundary(int parent_idx, int child_idx,
                           std::array<double, 3> body_accel_ms2);
  void restrict_interior(int parent_idx, int child_idx,
                         std::array<double, 3> body_accel_ms2);

  std::vector<LevelNode> levels_;
};

}  // namespace lbm
