#pragma once

#include <array>
#include <cstddef>
#include <span>
#include <vector>

namespace coupling {

// Axis-aligned bounding box in world meters for spatial overlap filtering.
struct WorldBox {
  std::array<float, 3> min{0.0f, 0.0f, 0.0f};
  std::array<float, 3> max{0.0f, 0.0f, 0.0f};

  bool overlaps(const WorldBox &other) const {
    return min[0] <= other.max[0] && other.min[0] <= max[0] &&
           min[1] <= other.max[1] && other.min[1] <= max[1] &&
           min[2] <= other.max[2] && other.min[2] <= max[2];
  }

  bool contains(std::array<float, 3> point) const {
    return point[0] >= min[0] && point[0] <= max[0] && point[1] >= min[1] &&
           point[1] <= max[1] && point[2] >= min[2] && point[2] <= max[2];
  }
};

// Solver-agnostic moving obstacle sample exported in world coordinates.
struct ObstacleSample {
  std::array<float, 3> position_m{0.0f, 0.0f, 0.0f};
  std::array<float, 3> velocity_ms{0.0f, 0.0f, 0.0f};
  float radius_m = 0.0f;
};

// Solver-agnostic world-space velocity query at a surface marker.
struct ForceQuery {
  std::array<float, 3> position_m{0.0f, 0.0f, 0.0f};
  std::array<float, 3> velocity_ms{0.0f, 0.0f, 0.0f};
};

// Fields return a weighted velocity sum (m/s) and its dimensionless weight.
// Surfaces receive the normalized velocity with unit weight.
struct VelocityResponse {
  std::array<float, 3> velocity_ms{0.0f, 0.0f, 0.0f};
  bool valid = false;
  float weight = 1.0f;
  // Solid-centered LBM queries also supply an unweighted fluid-neighbor sum.
  std::array<float, 3> fallback_sum_ms{};
  float fallback_weight = 0.0f;
};

inline constexpr float min_velocity_stencil_weight = 1.0e-6f;

// Shared by the in-process and MPI exchanges. Normalize after all fields
// contribute, using the fallback only when the full stencil has low weight.
class VelocityAccumulator {
 public:
  void add(const VelocityResponse &reply);
  VelocityResponse response() const;

 private:
  std::array<double, 3> velocity_sum_ms_{};
  std::array<double, 3> fallback_sum_ms_{};
  double weight_ = 0.0;
  double fallback_weight_ = 0.0;
};

// Interface implemented by continuous field solvers (e.g. LBM air slabs)
// participating in world-space multiphysics coupling.
class FieldParticipant {
 public:
  virtual ~FieldParticipant() = default;
  virtual WorldBox world_bounds() const = 0;
  virtual WorldBox velocity_bounds() const { return world_bounds(); }
  virtual void apply_coupled_obstacles(
      std::span<const ObstacleSample> obstacles) = 0;
  virtual void sample_world_velocities(
      std::span<const ForceQuery> queries,
      std::span<VelocityResponse> responses) const = 0;
};

// Interface implemented by free-surface or particle solvers (e.g. FLIP/APIC
// domains, SPH clouds) participating in world-space multiphysics coupling.
class SurfaceParticipant {
 public:
  virtual ~SurfaceParticipant() = default;
  virtual WorldBox world_bounds() const = 0;
  virtual void export_obstacle_samples(std::vector<ObstacleSample> &out) = 0;
  virtual void export_force_queries(std::vector<ForceQuery> &out) = 0;
  virtual void apply_velocity_responses(
      std::span<const VelocityResponse> responses, float dt) = 0;
};

// Generic world-space multiphysics coupler routing obstacle samples and
// velocity queries only between spatially overlapping FieldParticipant and
// SurfaceParticipant pairs. No participant knows another's grid or
// decomposition.
class WorldCoupler {
 public:
  void add_field(FieldParticipant &field);
  void add_surface(SurfaceParticipant &surface);

  std::size_t field_count() const { return fields_.size(); }
  std::size_t surface_count() const { return surfaces_.size(); }

  // Exports obstacle samples from all surfaces and routes overlapping samples
  // to each field participant.
  void exchange_obstacles();

  // Exports force queries from each surface, samples overlapping field
  // participants (combining their weighted contributions), and applies the
  // combined velocity responses for timestep `dt`.
  void exchange_forces(float dt);

 private:
  std::vector<FieldParticipant *> fields_;
  std::vector<SurfaceParticipant *> surfaces_;
};

}  // namespace coupling
