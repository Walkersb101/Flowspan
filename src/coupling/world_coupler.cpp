#include "coupling/world_coupler.hpp"

#include <cmath>
#include <stdexcept>

namespace coupling {

void VelocityAccumulator::add(const VelocityResponse &reply) {
  if (!reply.valid) return;
  weight_ += reply.weight;
  fallback_weight_ += reply.fallback_weight;
  for (std::size_t axis = 0; axis < velocity_sum_ms_.size(); ++axis) {
    velocity_sum_ms_[axis] += reply.velocity_ms[axis];
    fallback_sum_ms_[axis] += reply.fallback_sum_ms[axis];
  }
}

VelocityResponse VelocityAccumulator::response() const {
  const bool use_stencil = weight_ > min_velocity_stencil_weight;
  const double weight = use_stencil ? weight_ : fallback_weight_;
  if (weight <= 0.0) return {};
  const auto &sum = use_stencil ? velocity_sum_ms_ : fallback_sum_ms_;
  return {
      {static_cast<float>(sum[0] / weight), static_cast<float>(sum[1] / weight),
       static_cast<float>(sum[2] / weight)},
      true};
}

void WorldCoupler::add_field(FieldParticipant &field) {
  fields_.push_back(&field);
}

void WorldCoupler::add_surface(SurfaceParticipant &surface) {
  surfaces_.push_back(&surface);
}

void WorldCoupler::exchange_obstacles() {
  const std::size_t num_surfaces = surfaces_.size();
  const std::size_t num_fields = fields_.size();

  std::vector<WorldBox> surface_bounds(num_surfaces);
  std::vector<std::vector<ObstacleSample>> surface_obstacles(num_surfaces);
  for (std::size_t s = 0; s < num_surfaces; ++s) {
    surface_bounds[s] = surfaces_[s]->world_bounds();
    surface_obstacles[s].clear();
    surfaces_[s]->export_obstacle_samples(surface_obstacles[s]);
  }

  std::vector<ObstacleSample> gathered;
  for (std::size_t f = 0; f < num_fields; ++f) {
    const WorldBox fb = fields_[f]->world_bounds();
    gathered.clear();
    for (std::size_t s = 0; s < num_surfaces; ++s) {
      if (!fb.overlaps(surface_bounds[s])) continue;
      gathered.insert(gathered.end(), surface_obstacles[s].begin(),
                      surface_obstacles[s].end());
    }
    fields_[f]->apply_coupled_obstacles(gathered);
  }
}

void WorldCoupler::exchange_forces(float dt) {
  if (!std::isfinite(dt) || dt <= 0.0f) {
    throw std::invalid_argument(
        "WorldCoupler::exchange_forces dt must be positive");
  }

  const std::size_t num_fields = fields_.size();
  std::vector<WorldBox> field_bounds(num_fields);
  for (std::size_t f = 0; f < num_fields; ++f) {
    field_bounds[f] = fields_[f]->velocity_bounds();
  }

  std::vector<ForceQuery> queries;
  std::vector<VelocityResponse> field_responses;
  std::vector<VelocityAccumulator> accum;
  std::vector<VelocityResponse> combined;

  for (SurfaceParticipant *surface : surfaces_) {
    queries.clear();
    surface->export_force_queries(queries);
    if (queries.empty()) {
      surface->apply_velocity_responses({}, dt);
      continue;
    }

    const WorldBox sb = surface->world_bounds();
    const std::size_t nq = queries.size();
    accum.assign(nq, VelocityAccumulator{});

    for (std::size_t f = 0; f < num_fields; ++f) {
      if (!sb.overlaps(field_bounds[f])) continue;
      field_responses.assign(nq, VelocityResponse{});
      fields_[f]->sample_world_velocities(queries, field_responses);
      for (std::size_t q = 0; q < nq; ++q) {
        accum[q].add(field_responses[q]);
      }
    }

    combined.resize(nq);
    for (std::size_t q = 0; q < nq; ++q) {
      combined[q] = accum[q].response();
    }

    surface->apply_velocity_responses(combined, dt);
  }
}

}  // namespace coupling
