#include "coupling/world_coupler.hpp"

#include <cmath>
#include <stdexcept>

namespace coupling {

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
    field_bounds[f] = fields_[f]->world_bounds();
  }

  std::vector<ForceQuery> queries;
  std::vector<VelocityResponse> field_responses;
  std::vector<std::array<double, 3>> accum_u;
  std::vector<int> valid_count;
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
    accum_u.assign(nq, {0.0, 0.0, 0.0});
    valid_count.assign(nq, 0);

    for (std::size_t f = 0; f < num_fields; ++f) {
      if (!sb.overlaps(field_bounds[f])) continue;
      field_responses.assign(nq, VelocityResponse{});
      fields_[f]->sample_world_velocities(queries, field_responses);
      for (std::size_t q = 0; q < nq; ++q) {
        if (!field_responses[q].valid) continue;
        accum_u[q][0] += field_responses[q].velocity_ms[0];
        accum_u[q][1] += field_responses[q].velocity_ms[1];
        accum_u[q][2] += field_responses[q].velocity_ms[2];
        ++valid_count[q];
      }
    }

    combined.assign(nq, VelocityResponse{});
    for (std::size_t q = 0; q < nq; ++q) {
      if (valid_count[q] <= 0) continue;
      const double inv_n = 1.0 / double(valid_count[q]);
      combined[q].velocity_ms = {
          static_cast<float>(accum_u[q][0] * inv_n),
          static_cast<float>(accum_u[q][1] * inv_n),
          static_cast<float>(accum_u[q][2] * inv_n),
      };
      combined[q].valid = true;
    }

    surface->apply_velocity_responses(combined, dt);
  }
}

}  // namespace coupling
