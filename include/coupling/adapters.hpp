#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "coupling/world_coupler.hpp"
#include "flip/simulation.hpp"
#include "lbm/peer.hpp"
#include "lbm/solver.hpp"
#include "sim/transform.hpp"

namespace coupling {

// Adapts either a single-rank lbm::LbmSolver or a distributed lbm::LbmPeer
// slab to the solver-agnostic FieldParticipant interface.
class LbmFieldAdapter final : public FieldParticipant {
 public:
  explicit LbmFieldAdapter(lbm::LbmSolver &solver);
  explicit LbmFieldAdapter(lbm::LbmPeer &peer);

  WorldBox world_bounds() const override;
  WorldBox velocity_bounds() const override;
  void apply_coupled_obstacles(
      std::span<const ObstacleSample> obstacles) override;
  void sample_world_velocities(
      std::span<const ForceQuery> queries,
      std::span<VelocityResponse> responses) const override;

  // Number of LBM cells currently marked solid by coupled obstacles.
  std::size_t coupled_solid_count() const;

 private:
  const sim::Lattice3D &lattice() const;
  lbm::CellState cell_state_at_global(int global_i, int j, int k) const;
  bool owns_global_x(int global_i) const;
  std::array<double, 3> velocity_ms_at_global(int global_i, int j, int k) const;
  void init_tracking();

  lbm::LbmSolver *solver_ = nullptr;
  lbm::LbmPeer *peer_ = nullptr;
  std::vector<int> tracked_global_x_;
  std::vector<int> global_x_to_slot_;
  std::vector<std::uint8_t> coupled_mask_;
  std::vector<std::uint8_t> next_mask_;
  std::vector<std::array<double, 3>> vel_accum_;
  std::vector<int> vel_count_;
};

// Adapts a flip::Simulation with an arbitrary rigid world transform to the
// solver-agnostic SurfaceParticipant interface.
class FlipSurfaceAdapter final : public SurfaceParticipant {
 public:
  static constexpr float default_surface_phi_band_cells = 1.5f;

  FlipSurfaceAdapter(
      flip::Simulation &simulation,
      sim::RigidTransform3D transform = sim::RigidTransform3D::identity(),
      float drag_coefficient = 0.25f,
      float surface_phi_band_cells = default_surface_phi_band_cells);

  WorldBox world_bounds() const override;
  void export_obstacle_samples(std::vector<ObstacleSample> &out) override;
  void export_force_queries(std::vector<ForceQuery> &out) override;
  void apply_velocity_responses(std::span<const VelocityResponse> responses,
                                float dt) override;

  const sim::RigidTransform3D &transform() const { return transform_; }
  float drag_coefficient() const { return drag_coefficient_; }
  void set_drag_coefficient(float drag_coefficient);

 private:
  flip::Simulation *sim_ = nullptr;
  sim::RigidTransform3D transform_;
  float drag_coefficient_ = 0.25f;
  float surface_phi_band_cells_ = default_surface_phi_band_cells;
  std::vector<std::size_t> queried_particle_indices_;
};

}  // namespace coupling
