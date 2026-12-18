#include "coupling/adapters.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace coupling {
namespace {

inline constexpr float half_cell = 0.5f;

}  // namespace

LbmFieldAdapter::LbmFieldAdapter(lbm::LbmSolver &solver) : solver_(&solver) {
  init_tracking();
}

LbmFieldAdapter::LbmFieldAdapter(lbm::LbmPeer &peer) : peer_(&peer) {
  init_tracking();
}

void LbmFieldAdapter::init_tracking() {
  const auto &lat = lattice();
  global_x_to_slot_.assign(static_cast<std::size_t>(lat.nx), -1);
  tracked_global_x_.clear();

  auto register_x = [&](int gi) {
    if (global_x_to_slot_[static_cast<std::size_t>(gi)] >= 0) return;
    global_x_to_slot_[static_cast<std::size_t>(gi)] =
        static_cast<int>(tracked_global_x_.size());
    tracked_global_x_.push_back(gi);
  };

  if (solver_ != nullptr) {
    for (int i = 0; i < lat.nx; ++i) register_x(i);
  } else {
    const int x0 = peer_->x_offset();
    const int nxl = peer_->nx_local();
    for (int li = 0; li < nxl; ++li) register_x(x0 + li);
    register_x((x0 - 1 + lat.nx) % lat.nx);
    register_x((x0 + nxl) % lat.nx);
  }

  const std::size_t tracked_cells = tracked_global_x_.size() *
                                    static_cast<std::size_t>(lat.ny) *
                                    static_cast<std::size_t>(lat.nz);
  coupled_mask_.assign(tracked_cells, 0);
  next_mask_.assign(tracked_cells, 0);
  vel_accum_.assign(tracked_cells, {0.0, 0.0, 0.0});
  vel_count_.assign(tracked_cells, 0);
}

const sim::Lattice3D &LbmFieldAdapter::lattice() const {
  return solver_ != nullptr ? solver_->lattice() : peer_->global_lattice();
}

bool LbmFieldAdapter::owns_global_x(int global_i) const {
  if (solver_ != nullptr) {
    return global_i >= 0 && global_i < solver_->lattice().nx;
  }
  return peer_->owns_global_x(global_i);
}

lbm::CellState LbmFieldAdapter::cell_state_at_global(int global_i, int j,
                                                     int k) const {
  if (solver_ != nullptr) {
    return solver_->cell_state(global_i, j, k);
  }
  if (peer_->owns_global_x(global_i)) {
    return peer_->cell_state(global_i - peer_->x_offset(), j, k);
  }
  const int nx = peer_->global_lattice().nx;
  const int left_global = (peer_->x_offset() - 1 + nx) % nx;
  if (global_i == left_global) {
    return peer_->padded_cell_state(0, j, k);
  }
  return peer_->padded_cell_state(peer_->nx_local() + 1, j, k);
}

std::array<double, 3> LbmFieldAdapter::velocity_ms_at_global(int global_i,
                                                             int j,
                                                             int k) const {
  if (solver_ != nullptr) {
    return solver_->velocity_ms(global_i, j, k);
  }
  return peer_->velocity_ms_global(global_i, j, k);
}

WorldBox LbmFieldAdapter::world_bounds() const {
  const auto &lat = lattice();
  const float h = lat.spacing;
  const int x_begin = solver_ != nullptr ? 0 : peer_->x_offset();
  const int x_count = solver_ != nullptr ? lat.nx : peer_->nx_local();
  return WorldBox{
      {lat.origin[0] + static_cast<float>(x_begin) * h, lat.origin[1],
       lat.origin[2]},
      {lat.origin[0] + static_cast<float>(x_begin + x_count) * h,
       lat.origin[1] + static_cast<float>(lat.ny) * h,
       lat.origin[2] + static_cast<float>(lat.nz) * h},
  };
}

WorldBox LbmFieldAdapter::velocity_bounds() const {
  auto bounds = world_bounds();
  if (peer_ == nullptr) return bounds;

  const auto &lat = lattice();
  const int begin = peer_->x_offset();
  const int end = begin + peer_->nx_local();
  // A stencil can reach into the adjacent cell. Periodic end slabs can
  // contribute at either end of the domain, so their AABB spans the domain.
  if (begin == 0 || end == lat.nx) {
    bounds.min[0] = lat.origin[0];
    bounds.max[0] = lat.origin[0] + lat.nx * lat.spacing;
  } else {
    bounds.min[0] = lat.origin[0] + (begin - 1) * lat.spacing;
    bounds.max[0] = lat.origin[0] + (end + 1) * lat.spacing;
  }
  return bounds;
}

void LbmFieldAdapter::apply_coupled_obstacles(
    std::span<const ObstacleSample> obstacles) {
  const auto &lat = lattice();
  const int nx = lat.nx;
  const int ny = lat.ny;
  const int nz = lat.nz;
  const float h = lat.spacing;
  const std::size_t n_slots_x = tracked_global_x_.size();

  auto slot_index = [&](int slot_x, int j, int k) -> std::size_t {
    return (static_cast<std::size_t>(k) * static_cast<std::size_t>(ny) +
            static_cast<std::size_t>(j)) *
               n_slots_x +
           static_cast<std::size_t>(slot_x);
  };

  std::fill(next_mask_.begin(), next_mask_.end(), 0);
  std::fill(vel_accum_.begin(), vel_accum_.end(),
            std::array<double, 3>{0.0, 0.0, 0.0});
  std::fill(vel_count_.begin(), vel_count_.end(), 0);

  for (const ObstacleSample &sample : obstacles) {
    const float r_eff = std::max(sample.radius_m, half_cell * h);
    const float r_sq = r_eff * r_eff;
    const int i_min = std::clamp(
        static_cast<int>(
            std::floor((sample.position_m[0] - r_eff - lat.origin[0]) / h)),
        0, nx - 1);
    const int i_max = std::clamp(
        static_cast<int>(
            std::floor((sample.position_m[0] + r_eff - lat.origin[0]) / h)),
        0, nx - 1);
    const int j_min = std::clamp(
        static_cast<int>(
            std::floor((sample.position_m[1] - r_eff - lat.origin[1]) / h)),
        0, ny - 1);
    const int j_max = std::clamp(
        static_cast<int>(
            std::floor((sample.position_m[1] + r_eff - lat.origin[1]) / h)),
        0, ny - 1);
    const int k_min = std::clamp(
        static_cast<int>(
            std::floor((sample.position_m[2] - r_eff - lat.origin[2]) / h)),
        0, nz - 1);
    const int k_max = std::clamp(
        static_cast<int>(
            std::floor((sample.position_m[2] + r_eff - lat.origin[2]) / h)),
        0, nz - 1);

    for (int k = k_min; k <= k_max; ++k) {
      const float cz = lat.origin[2] + (static_cast<float>(k) + half_cell) * h;
      const float dz = cz - sample.position_m[2];
      for (int j = j_min; j <= j_max; ++j) {
        const float cy =
            lat.origin[1] + (static_cast<float>(j) + half_cell) * h;
        const float dy = cy - sample.position_m[1];
        for (int gi = i_min; gi <= i_max; ++gi) {
          const int sx = global_x_to_slot_[static_cast<std::size_t>(gi)];
          if (sx < 0) continue;
          const float cx =
              lat.origin[0] + (static_cast<float>(gi) + half_cell) * h;
          const float dx = cx - sample.position_m[0];
          if (dx * dx + dy * dy + dz * dz > r_sq) continue;

          const std::size_t sidx = slot_index(sx, j, k);
          // Preserve static walls set outside coupling.
          if (coupled_mask_[sidx] == 0 &&
              cell_state_at_global(gi, j, k) == lbm::CellState::solid) {
            continue;
          }
          next_mask_[sidx] = 1;
          vel_accum_[sidx][0] += static_cast<double>(sample.velocity_ms[0]);
          vel_accum_[sidx][1] += static_cast<double>(sample.velocity_ms[1]);
          vel_accum_[sidx][2] += static_cast<double>(sample.velocity_ms[2]);
          ++vel_count_[sidx];
        }
      }
    }
  }

  for (int k = 0; k < nz; ++k) {
    for (int j = 0; j < ny; ++j) {
      for (std::size_t sx = 0; sx < n_slots_x; ++sx) {
        const int gi = tracked_global_x_[sx];
        const std::size_t sidx = slot_index(static_cast<int>(sx), j, k);
        if (next_mask_[sidx] != 0) {
          const double inv_c = 1.0 / static_cast<double>(vel_count_[sidx]);
          const std::array<double, 3> wall_u{
              vel_accum_[sidx][0] * inv_c,
              vel_accum_[sidx][1] * inv_c,
              vel_accum_[sidx][2] * inv_c,
          };
          if (solver_ != nullptr) {
            solver_->set_solid(gi, j, k, wall_u);
          } else {
            peer_->set_solid(gi, j, k, wall_u);
          }
        } else if (coupled_mask_[sidx] != 0) {
          if (solver_ != nullptr) {
            solver_->refill_fluid_cell(gi, j, k);
          } else {
            peer_->refill_fluid_cell(gi, j, k);
          }
        }
      }
    }
  }

  coupled_mask_.swap(next_mask_);
}

void LbmFieldAdapter::sample_world_velocities(
    std::span<const ForceQuery> queries,
    std::span<VelocityResponse> responses) const {
  if (responses.size() != queries.size()) {
    throw std::invalid_argument(
        "LbmFieldAdapter::sample_world_velocities response size mismatch");
  }

  const auto &lat = lattice();
  const int nx = lat.nx;
  const int ny = lat.ny;
  const int nz = lat.nz;
  const float h = lat.spacing;
  const WorldBox bounds = velocity_bounds();

  for (std::size_t q = 0; q < queries.size(); ++q) {
    auto &reply = responses[q];
    reply = VelocityResponse{};
    const auto &pos = queries[q].position_m;
    if (!bounds.contains(pos)) continue;

    const float gx = (pos[0] - lat.origin[0]) / h - half_cell;
    const float gy = (pos[1] - lat.origin[1]) / h - half_cell;
    const float gz = (pos[2] - lat.origin[2]) / h - half_cell;
    const int i0 = static_cast<int>(std::floor(gx));
    const int j0 = static_cast<int>(std::floor(gy));
    const int k0 = static_cast<int>(std::floor(gz));
    const float fx = gx - static_cast<float>(i0);
    const float fy = gy - static_cast<float>(j0);
    const float fz = gz - static_cast<float>(k0);

    double weight_sum = 0.0;
    std::array<double, 3> u_sum{0.0, 0.0, 0.0};
    for (int dk = 0; dk <= 1; ++dk) {
      const int nk = k0 + dk;
      if (nk < 0 || nk >= nz) continue;
      const double wz =
          dk != 0 ? static_cast<double>(fz) : static_cast<double>(1.0f - fz);
      for (int dj = 0; dj <= 1; ++dj) {
        const int nj = j0 + dj;
        if (nj < 0 || nj >= ny) continue;
        const double wy =
            dj != 0 ? static_cast<double>(fy) : static_cast<double>(1.0f - fy);
        for (int di = 0; di <= 1; ++di) {
          const int ni = ((i0 + di) % nx + nx) % nx;
          if (!owns_global_x(ni)) continue;
          if (cell_state_at_global(ni, nj, nk) != lbm::CellState::fluid) {
            continue;
          }
          const double wx = di != 0 ? static_cast<double>(fx)
                                    : static_cast<double>(1.0f - fx);
          const double w = wx * wy * wz;
          const auto u = velocity_ms_at_global(ni, nj, nk);
          u_sum[0] += w * u[0];
          u_sum[1] += w * u[1];
          u_sum[2] += w * u[2];
          weight_sum += w;
        }
      }
    }

    reply.velocity_ms = {static_cast<float>(u_sum[0]),
                         static_cast<float>(u_sum[1]),
                         static_cast<float>(u_sum[2])};
    reply.weight = static_cast<float>(weight_sum);
    if (reply.weight <= min_velocity_stencil_weight) {
      u_sum = {};
      // Fallback for a query sitting at the exact center of a solid obstacle
      // cell (where the other 7 trilinear weights are zero): average active
      // D3Q19 fluid neighbors around the containing cell.
      const int ci =
          std::clamp(static_cast<int>(std::floor((pos[0] - lat.origin[0]) / h)),
                     0, nx - 1);
      const int cj =
          std::clamp(static_cast<int>(std::floor((pos[1] - lat.origin[1]) / h)),
                     0, ny - 1);
      const int ck =
          std::clamp(static_cast<int>(std::floor((pos[2] - lat.origin[2]) / h)),
                     0, nz - 1);
      int neighbor_count = 0;
      for (std::size_t d = 1; d < lbm::d3q19_directions; ++d) {
        const int ni = ((ci + lbm::d3q19_c[d][0]) % nx + nx) % nx;
        const int nj = cj + lbm::d3q19_c[d][1];
        const int nk = ck + lbm::d3q19_c[d][2];
        if (nj < 0 || nj >= ny || nk < 0 || nk >= nz) continue;
        if (!owns_global_x(ni)) continue;
        if (cell_state_at_global(ni, nj, nk) != lbm::CellState::fluid) {
          continue;
        }
        const auto u = velocity_ms_at_global(ni, nj, nk);
        u_sum[0] += u[0];
        u_sum[1] += u[1];
        u_sum[2] += u[2];
        ++neighbor_count;
      }
      reply.fallback_sum_ms = {static_cast<float>(u_sum[0]),
                               static_cast<float>(u_sum[1]),
                               static_cast<float>(u_sum[2])};
      reply.fallback_weight = static_cast<float>(neighbor_count);
    }
    reply.valid = reply.weight > 0.0f || reply.fallback_weight > 0.0f;
  }
}

std::size_t LbmFieldAdapter::coupled_solid_count() const {
  std::size_t count = 0;
  for (std::uint8_t m : coupled_mask_) {
    if (m != 0) ++count;
  }
  return count;
}

FlipSurfaceAdapter::FlipSurfaceAdapter(flip::Simulation &simulation,
                                       sim::RigidTransform3D transform,
                                       float drag_coefficient,
                                       float surface_phi_band_cells)
    : sim_(&simulation),
      transform_(transform),
      drag_coefficient_(drag_coefficient),
      surface_phi_band_cells_(surface_phi_band_cells) {
  if (!std::isfinite(drag_coefficient_) || drag_coefficient_ < 0.0f) {
    throw std::invalid_argument(
        "FlipSurfaceAdapter drag_coefficient must be finite and non-negative");
  }
  if (!std::isfinite(surface_phi_band_cells_) ||
      surface_phi_band_cells_ <= 0.0f) {
    throw std::invalid_argument(
        "FlipSurfaceAdapter surface_phi_band_cells must be positive");
  }
}

void FlipSurfaceAdapter::set_drag_coefficient(float drag_coefficient) {
  if (!std::isfinite(drag_coefficient) || drag_coefficient < 0.0f) {
    throw std::invalid_argument(
        "FlipSurfaceAdapter drag_coefficient must be finite and non-negative");
  }
  drag_coefficient_ = drag_coefficient;
}

WorldBox FlipSurfaceAdapter::world_bounds() const {
  const auto &cells = sim_->grid.cells;
  const float h = cells.spacing;
  const std::array<float, 3> local_min = cells.origin;
  const std::array<float, 3> local_max{
      cells.origin[0] + static_cast<float>(cells.nx) * h,
      cells.origin[1] + static_cast<float>(cells.ny) * h,
      cells.origin[2] + static_cast<float>(cells.nz) * h,
  };

  WorldBox box{
      {std::numeric_limits<float>::infinity(),
       std::numeric_limits<float>::infinity(),
       std::numeric_limits<float>::infinity()},
      {-std::numeric_limits<float>::infinity(),
       -std::numeric_limits<float>::infinity(),
       -std::numeric_limits<float>::infinity()},
  };

  for (int cx = 0; cx <= 1; ++cx) {
    for (int cy = 0; cy <= 1; ++cy) {
      for (int cz = 0; cz <= 1; ++cz) {
        const std::array<float, 3> corner{
            cx != 0 ? local_max[0] : local_min[0],
            cy != 0 ? local_max[1] : local_min[1],
            cz != 0 ? local_max[2] : local_min[2],
        };
        const auto world_corner = transform_.point_to_world(corner);
        for (int axis = 0; axis < 3; ++axis) {
          box.min[axis] = std::min(box.min[axis], world_corner[axis]);
          box.max[axis] = std::max(box.max[axis], world_corner[axis]);
        }
      }
    }
  }
  return box;
}

void FlipSurfaceAdapter::export_obstacle_samples(
    std::vector<ObstacleSample> &out) {
  out.clear();
  const auto &grid = sim_->grid;
  const auto &cells = grid.cells;
  const float radius_m = half_cell * cells.spacing;

  for (int k = 0; k < cells.nz; ++k) {
    for (int j = 0; j < cells.ny; ++j) {
      for (int i = 0; i < cells.nx; ++i) {
        const std::size_t idx = cells.index(i, j, k);
        if (grid.cell_types[idx] != flip::CellType::fluid) continue;

        const std::array<float, 3> local_pos =
            cells.position(i, j, k, {half_cell, half_cell, half_cell});
        const std::array<float, 3> local_vel{
            half_cell *
                (grid.velocity.u(i, j, k) + grid.velocity.u(i + 1, j, k)),
            half_cell *
                (grid.velocity.v(i, j, k) + grid.velocity.v(i, j + 1, k)),
            half_cell *
                (grid.velocity.w(i, j, k) + grid.velocity.w(i, j, k + 1)),
        };
        out.push_back(ObstacleSample{
            transform_.point_to_world(local_pos),
            transform_.vector_to_world(local_vel),
            radius_m,
        });
      }
    }
  }
}

void FlipSurfaceAdapter::export_force_queries(std::vector<ForceQuery> &out) {
  out.clear();
  queried_particle_indices_.clear();
  if (drag_coefficient_ <= 0.0f) return;

  const auto &cells = sim_->grid.cells;
  const float h = cells.spacing;
  const float phi_limit = -surface_phi_band_cells_ * h;
  const auto &p = sim_->particles;
  const auto &phi = sim_->grid.phi;

  out.reserve(p.size());
  queried_particle_indices_.reserve(p.size());

  for (std::size_t idx = 0; idx < p.size(); ++idx) {
    const int ci = std::clamp(
        static_cast<int>((p.x[idx] - cells.origin[0]) / h), 0, cells.nx - 1);
    const int cj = std::clamp(
        static_cast<int>((p.y[idx] - cells.origin[1]) / h), 0, cells.ny - 1);
    const int ck = std::clamp(
        static_cast<int>((p.z[idx] - cells.origin[2]) / h), 0, cells.nz - 1);
    // Only apply aerodynamic drag near the free surface.
    if (phi(ci, cj, ck) < phi_limit) continue;

    out.push_back(ForceQuery{
        transform_.point_to_world({p.x[idx], p.y[idx], p.z[idx]}),
        transform_.vector_to_world({p.vx[idx], p.vy[idx], p.vz[idx]}),
    });
    queried_particle_indices_.push_back(idx);
  }
}

void FlipSurfaceAdapter::apply_velocity_responses(
    std::span<const VelocityResponse> responses, float dt) {
  if (!std::isfinite(dt) || dt <= 0.0f) {
    throw std::invalid_argument(
        "FlipSurfaceAdapter::apply_velocity_responses dt must be positive");
  }
  if (responses.size() != queried_particle_indices_.size()) {
    throw std::invalid_argument(
        "FlipSurfaceAdapter::apply_velocity_responses size mismatch");
  }
  if (drag_coefficient_ <= 0.0f) return;

  auto &p = sim_->particles;
  for (std::size_t q = 0; q < responses.size(); ++q) {
    if (!responses[q].valid) continue;
    const std::size_t idx = queried_particle_indices_[q];
    const auto u_air_local =
        transform_.vector_to_local(responses[q].velocity_ms);
    const float rel_x = u_air_local[0] - p.vx[idx];
    const float rel_y = u_air_local[1] - p.vy[idx];
    const float rel_z = u_air_local[2] - p.vz[idx];
    const float rel_speed =
        std::sqrt(rel_x * rel_x + rel_y * rel_y + rel_z * rel_z);
    const float factor = drag_coefficient_ * rel_speed * dt;
    const float alpha = factor / (1.0f + factor);
    p.vx[idx] += alpha * rel_x;
    p.vy[idx] += alpha * rel_y;
    p.vz[idx] += alpha * rel_z;
  }
}

}  // namespace coupling
