#include "coupling/wind_water.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

#include "flip/plic.hpp"
#include "sim/scene_config.hpp"

namespace coupling {
namespace {

inline constexpr float half_cell = 0.5f;
inline constexpr float surface_phi_band_cells = 1.5f;
inline constexpr double min_stencil_weight = 1.0e-6;

lbm::LbmUnits make_air_units(const sim::Lattice3D &lattice, float flip_dt,
                             const WindWaterOptions &options) {
  if (options.lbm_substeps <= 0)
    throw std::invalid_argument("lbm_substeps must be positive");
  if (!std::isfinite(flip_dt) || flip_dt <= 0.0f)
    throw std::invalid_argument("flip_dt must be positive");
  return lbm::LbmUnits{
      double(lattice.spacing),
      double(flip_dt) / double(options.lbm_substeps),
      options.air_density_kg_m3,
      options.air_kinematic_viscosity_m2_s,
      options.air_smagorinsky_cs,
  };
}

// Trilinear sampling of the LBM air velocity (m/s) at a world position.
// Cell-centered velocities live at (i + 1/2) h. Stencil weights are
// w = prod_axis (1 - |x - x_c| / h); weights of solid/water, wall, or
// out-of-range cells are dropped and the rest renormalized, so the sample
// is the weighted mean over active air cells only. Periodic in x.
// Returns false if no active air cell has non-zero weight.
bool sample_air_velocity(const lbm::LbmSolver &air,
                         const sim::Lattice3D &lattice,
                         std::array<float, 3> position,
                         std::array<float, 3> &u_air_ms) {
  const int nx = lattice.nx, ny = lattice.ny, nz = lattice.nz;
  const float h = lattice.spacing;
  const float gx = (position[0] - lattice.origin[0]) / h - half_cell;
  const float gy = (position[1] - lattice.origin[1]) / h - half_cell;
  const float gz = (position[2] - lattice.origin[2]) / h - half_cell;
  const int i0 = static_cast<int>(std::floor(gx));
  const int j0 = static_cast<int>(std::floor(gy));
  const int k0 = static_cast<int>(std::floor(gz));
  const float fx = gx - float(i0), fy = gy - float(j0), fz = gz - float(k0);

  double weight_sum = 0.0;
  std::array<double, 3> u_sum{0.0, 0.0, 0.0};
  for (int dk = 0; dk <= 1; ++dk) {
    const int nk = k0 + dk;
    if (nk < 1 || nk >= nz - 1) continue;
    const double wz = dk ? fz : 1.0f - fz;
    for (int dj = 0; dj <= 1; ++dj) {
      const int nj = j0 + dj;
      if (nj < 1 || nj >= ny - 1) continue;
      const double wy = dj ? fy : 1.0f - fy;
      for (int di = 0; di <= 1; ++di) {
        const int ni = ((i0 + di) % nx + nx) % nx;
        if (air.cell_state(ni, nj, nk) != lbm::CellState::fluid) continue;
        const double wx = di ? fx : 1.0f - fx;
        const double w = wx * wy * wz;
        const auto u = air.velocity_ms(ni, nj, nk);
        u_sum[0] += w * u[0];
        u_sum[1] += w * u[1];
        u_sum[2] += w * u[2];
        weight_sum += w;
      }
    }
  }
  if (weight_sum <= min_stencil_weight) return false;
  const double inv_w = 1.0 / weight_sum;
  u_air_ms = {float(u_sum[0] * inv_w), float(u_sum[1] * inv_w),
              float(u_sum[2] * inv_w)};
  return true;
}

// Inclusive bounds of the world-space axis-aligned LBM lattice.
bool inside_box(std::array<float, 3> pos, std::array<float, 3> lower,
                std::array<float, 3> upper) {
  for (std::size_t axis = 0; axis < pos.size(); ++axis)
    if (!(pos[axis] >= lower[axis] && pos[axis] <= upper[axis])) return false;
  return true;
}

std::array<float, 3> lattice_upper(const sim::Lattice3D &lattice) {
  return lattice.position(lattice.nx, lattice.ny, lattice.nz, {});
}

// Prefer the finest available stencil of active air cells. When a refinement
// level has no usable stencil, retry on its coarser levels.
bool sample_active_air(const lbm::LbmNestedGrid &air,
                       std::array<float, 3> position,
                       std::array<float, 3> &velocity) {
  int sampled_depth = -1;
  for (int lvl = air.level_count() - 1; lvl >= 0; --lvl) {
    const int depth = air.level_depth(lvl);
    if (depth <= sampled_depth) continue;
    const auto &solver = air.level(lvl);
    const auto &lattice = solver.lattice();
    if (inside_box(position, lattice.origin, lattice_upper(lattice)) &&
        sample_air_velocity(solver, lattice, position, velocity))
      sampled_depth = depth;
  }
  return sampled_depth >= 0;
}

float funnel_floor_y(const sim::Lattice3D &lattice, float left_height,
                     float local_x) {
  const float length = lattice.nx * lattice.spacing;
  const float x_from_left =
      std::clamp(local_x - lattice.origin[0], 0.0f, length);
  return lattice.origin[1] + left_height * (1.0f - x_from_left / length);
}

bool has_adjacent_air(const flip::MacGrid &grid,
                      std::array<float, 3> position) {
  const auto &lattice = grid.cells;
  const std::array extent{lattice.nx, lattice.ny, lattice.nz};
  std::array<int, 3> cell{};
  for (std::size_t axis = 0; axis < cell.size(); ++axis) {
    const float coord =
        (position[axis] - lattice.origin[axis]) / lattice.spacing;
    if (!(coord >= 0.0f && coord < extent[axis])) return false;
    cell[axis] = static_cast<int>(coord);
  }
  if (grid.cell_types[lattice.index(cell[0], cell[1], cell[2])] !=
      flip::CellType::fluid)
    return false;
  for (std::size_t axis = 0; axis < cell.size(); ++axis) {
    for (int offset : {-1, 1}) {
      auto neighbor = cell;
      neighbor[axis] += offset;
      if (neighbor[axis] >= 0 && neighbor[axis] < extent[axis] &&
          grid.cell_types[lattice.index(neighbor[0], neighbor[1],
                                        neighbor[2])] == flip::CellType::air)
        return true;
    }
  }
  return false;
}

}  // namespace

WindWaterSimulation::WindWaterSimulation(sim::Lattice3D lattice, float flip_dt,
                                         WindWaterOptions options)
    : lattice_(lattice),
      flip_dt_(flip_dt),
      options_(options),
      water_(lattice_),
      air_(lattice_, make_air_units(lattice_, flip_dt_, options_)) {
  water_.flip_ratio = options_.water_flip_ratio;
  // Set top, bottom, front, and back channel walls as solid in LBM (periodic
  // in x so wind flows continuously through the channel).
  const int nx = lattice_.nx, ny = lattice_.ny, nz = lattice_.nz;
  for (int k = 0; k < nz; ++k) {
    for (int j = 0; j < ny; ++j) {
      for (int i = 0; i < nx; ++i) {
        if (j == 0 || j == ny - 1 || k == 0 || k == nz - 1)
          air_.set_solid(i, j, k);
      }
    }
  }
}

void WindWaterSimulation::seed_water_block(std::array<float, 3> origin,
                                           std::array<float, 3> size,
                                           std::array<int, 3> samples,
                                           std::array<float, 3> velocity) {
  auto &p = water_.particles;
  for (int k = 0; k < samples[2]; ++k) {
    for (int j = 0; j < samples[1]; ++j) {
      for (int i = 0; i < samples[0]; ++i) {
        p.x.push_back(origin[0] +
                      (float(i) + half_cell) / float(samples[0]) * size[0]);
        p.y.push_back(origin[1] +
                      (float(j) + half_cell) / float(samples[1]) * size[1]);
        p.z.push_back(origin[2] +
                      (float(k) + half_cell) / float(samples[2]) * size[2]);
        p.vx.push_back(velocity[0]);
        p.vy.push_back(velocity[1]);
        p.vz.push_back(velocity[2]);
        for (auto *affine : {&p.c_ux, &p.c_uy, &p.c_uz, &p.c_vx, &p.c_vy,
                             &p.c_vz, &p.c_wx, &p.c_wy, &p.c_wz})
          affine->push_back(0.0f);
      }
    }
  }
  flip::add_volume_fraction_block(
      water_.grid.volume_fraction, origin,
      {origin[0] + size[0], origin[1] + size[1], origin[2] + size[2]});
  water_.transfer_particles_to_grid();
  if (water_.transfer_mode == flip::TransferMode::apic) {
    std::vector<flip::PlicPlane> planes;
    flip::reconstruct_plic(water_.grid.volume_fraction, planes, water_.grid.phi,
                           water_.grid.cell_types);
  }
  sync_water_obstacles_to_air();
}

void WindWaterSimulation::sync_water_obstacles_to_air() {
  const int nx = lattice_.nx, ny = lattice_.ny, nz = lattice_.nz;
  const auto &grid = water_.grid;
  for (int k = 1; k < nz - 1; ++k) {
    for (int j = 1; j < ny - 1; ++j) {
      for (int i = 0; i < nx; ++i) {
        const auto idx = lattice_.index(i, j, k);
        const bool is_water = (grid.cell_types[idx] == flip::CellType::fluid);
        if (is_water) {
          const double vx = half_cell * (grid.velocity.u(i, j, k) +
                                         grid.velocity.u(i + 1, j, k));
          const double vy = half_cell * (grid.velocity.v(i, j, k) +
                                         grid.velocity.v(i, j + 1, k));
          const double vz = half_cell * (grid.velocity.w(i, j, k) +
                                         grid.velocity.w(i, j, k + 1));
          air_.set_solid(i, j, k, {vx, vy, vz});
        } else if (air_.cell_state(i, j, k) == lbm::CellState::solid) {
          air_.refill_fluid_cell(i, j, k);
        }
      }
    }
  }
}

void WindWaterSimulation::apply_air_drag_to_water() {
  if (options_.drag_coefficient <= 0.0f) return;
  const int nx = lattice_.nx, ny = lattice_.ny, nz = lattice_.nz;
  const float h = lattice_.spacing;
  const float phi_limit = -surface_phi_band_cells * h;
  auto &p = water_.particles;
  const auto &phi = water_.grid.phi;

  for (std::size_t idx = 0; idx < p.size(); ++idx) {
    const int ci = std::clamp(
        static_cast<int>((p.x[idx] - lattice_.origin[0]) / h), 0, nx - 1);
    const int cj = std::clamp(
        static_cast<int>((p.y[idx] - lattice_.origin[1]) / h), 0, ny - 1);
    const int ck = std::clamp(
        static_cast<int>((p.z[idx] - lattice_.origin[2]) / h), 0, nz - 1);
    // Only apply aerodynamic wind drag near the free surface.
    if (phi(ci, cj, ck) < phi_limit) continue;

    std::array<float, 3> u_air;
    if (!sample_air_velocity(air_, lattice_, {p.x[idx], p.y[idx], p.z[idx]},
                             u_air))
      continue;
    const float rel_x = u_air[0] - p.vx[idx];
    const float rel_y = u_air[1] - p.vy[idx];
    const float rel_z = u_air[2] - p.vz[idx];
    const float rel_speed =
        std::sqrt(rel_x * rel_x + rel_y * rel_y + rel_z * rel_z);
    const float factor = options_.drag_coefficient * rel_speed * flip_dt_;
    const float alpha = factor / (1.0f + factor);
    p.vx[idx] += alpha * rel_x;
    p.vy[idx] += alpha * rel_y;
    p.vz[idx] += alpha * rel_z;
  }
}

void WindWaterSimulation::step() {
  // 1. Update LBM moving water obstacle mask & refill newly exposed air cells.
  sync_water_obstacles_to_air();

  // 2. Subcycle LBM air solver over the FLIP timestep.
  for (int s = 0; s < options_.lbm_substeps; ++s)
    air_.step(options_.wind_accel_ms2);

  // 3. Apply aerodynamic wind drag from LBM air onto free-surface FLIP markers.
  apply_air_drag_to_water();

  // 4. Advance FLIP water one timestep.
  water_.step(flip_dt_);
}

WindWaterDiagnostics WindWaterSimulation::diagnostics() const {
  WindWaterDiagnostics out;
  const auto w_diag = water_.diagnostics();
  const auto a_diag = air_.diagnostics();
  out.max_water_speed_ms = w_diag.max_speed;
  out.max_water_divergence = w_diag.max_abs_divergence;
  out.max_air_speed_ms = a_diag.max_speed_ms;
  out.max_air_mach = a_diag.max_speed_lb * std::sqrt(lbm::inv_cs_squared);
  out.water_particles = water_.particles.size();
  out.air_cells = a_diag.fluid_cells;
  if (!water_.particles.vx.empty()) {
    double sum_vx = 0.0;
    for (float vx : water_.particles.vx) sum_vx += vx;
    out.mean_water_vx_ms = sum_vx / double(water_.particles.vx.size());
  }
  return out;
}

WindWaterfallSimulation::WindWaterfallSimulation(
    sim::Lattice3D main_cube, flip::ChimeraDomainSpec outlet_pipe,
    sim::ParticleSource source, sim::ParticleSink sink, float flip_dt,
    WindWaterOptions options)
    : WindWaterfallSimulation(
          std::vector<flip::ChimeraDomainSpec>{
              {main_cube, sim::RigidTransform3D::identity(), 1}, outlet_pipe},
          source, sink, flip_dt, options) {}

WindWaterfallSimulation::WindWaterfallSimulation(
    std::vector<flip::ChimeraDomainSpec> water_domains,
    sim::ParticleSource source, sim::ParticleSink sink, float flip_dt,
    WindWaterOptions options)
    : WindWaterfallSimulation(water_domains, water_domains.at(0).lattice,
                              source, sink, flip_dt, options, {}) {}

WindWaterfallSimulation::WindWaterfallSimulation(
    std::vector<flip::ChimeraDomainSpec> water_domains,
    sim::Lattice3D air_lattice, sim::ParticleSource source,
    sim::ParticleSink sink, float flip_dt, WindWaterOptions options,
    flip::ChimeraOptions chimera_options)
    : main_lattice_(water_domains.at(0).lattice),
      flip_dt_(flip_dt),
      options_(options),
      source_(source),
      sink_(sink),
      chimera_(std::move(water_domains), chimera_options),
      air_(air_lattice, make_air_units(air_lattice, flip_dt_, options_)) {
  options_.spray.validate();
  const auto [nx, ny, nz] =
      std::array{air_lattice.nx, air_lattice.ny, air_lattice.nz};
  for (int k = 0; k < nz; ++k) {
    for (int j = 0; j < ny; ++j) {
      for (int i = 0; i < nx; ++i) {
        if (j == 0 || j == ny - 1 || k == 0 || k == nz - 1)
          air_.level(0).set_solid(i, j, k);
      }
    }
  }

  lbm_node_id_ = time_coordinator_.add_participant(sim::sync::ParticipantSpec{
      .name = "lbm_air",
      .fixed_step = true,
      .fixed_dt_s = air_.level(0).units().dt_s,
      .max_substeps = std::max(1, options_.lbm_substeps * 4),
  });
  flip_node_id_ = time_coordinator_.add_participant(sim::sync::ParticipantSpec{
      .name = "flip_water",
      .fixed_step = false,
      .max_substeps = 8,
  });
  time_coordinator_.add_coupling(
      lbm_node_id_, flip_node_id_,
      sim::sync::CouplingPolicy::rendezvous_at_window);
  last_flip_step_dt_s_ = static_cast<double>(flip_dt_);
}

WindWaterfallSimulation WindWaterfallSimulation::from_scene_config(
    const sim::SceneConfig &cfg) {
  cfg.validate();
  if (cfg.fluid_domains.size() < 2 || cfg.air_domains.size() != 1 ||
      cfg.sources.size() != 1 || cfg.sinks.size() != 1) {
    throw std::invalid_argument(
        "Wind waterfall requires at least two water domains and exactly one "
        "air domain, source, and sink");
  }

  std::vector<flip::ChimeraDomainSpec> water_domains;
  water_domains.reserve(cfg.fluid_domains.size());
  for (const auto &domain : cfg.fluid_domains) {
    water_domains.push_back(
        {domain.lattice, domain.transform, domain.substeps_per_window});
  }

  const auto &air = cfg.air_domains.front();
  WindWaterfallSimulation simulation(
      std::move(water_domains), air.lattice, cfg.sources.front(),
      cfg.sinks.front(), cfg.frame_dt_s,
      WindWaterOptions{
          .lbm_substeps = air.lbm_substeps,
          .wind_accel_ms2 = air.wind_accel_ms2,
          .drag_coefficient = cfg.coupling.drag_coefficient,
          .funnel_left_height_m = cfg.coupling.funnel_left_height_m,
          .air_kinematic_viscosity_m2_s = air.kinematic_viscosity_m2_s,
          .air_smagorinsky_cs = air.smagorinsky_cs,
          .water_flip_ratio = cfg.fluid_domains.front().flip_ratio,
          .spray = {.gravity_ms2 = cfg.gravity_ms2},
      },
      flip::ChimeraOptions{.world_gravity = cfg.gravity_ms2});
  for (std::size_t d = 0; d < cfg.fluid_domains.size(); ++d) {
    const auto &domain = cfg.fluid_domains[d];
    const auto idx = static_cast<int>(d);
    auto &water = simulation.chimera_.domain(idx);
    water.gravity = domain.transform.vector_to_local(cfg.gravity_ms2);
    water.transfer_mode =
        domain.use_apic ? flip::TransferMode::apic : flip::TransferMode::flip;
    water.flip_ratio = domain.flip_ratio;
    water.vorticity_confinement = domain.vorticity_confinement;
  }

  for (const auto &region : air.nested_regions) {
    simulation.add_air_refinement_region(region.world_min, region.world_max,
                                         region.refinement_factor,
                                         region.buffer_cells);
  }
  return simulation;
}

void WindWaterfallSimulation::sync_cube_water_to_air() {
  const auto &grid = chimera_.domain(0).grid;
  const auto &transform = chimera_.spec(0).transform;
  const auto &units = air_.level(0).units();
  constexpr double max_wall_speed_lb = 0.10;
  const double max_wall_ms = max_wall_speed_lb * units.dx_m / units.dt_s;
  const std::array water_extent{main_lattice_.nx, main_lattice_.ny,
                                main_lattice_.nz};
  water_solid_mask_.resize(static_cast<std::size_t>(air_.level_count()));
  for (int lvl = 0; lvl < air_.level_count(); ++lvl) {
    auto &air = air_.level(lvl);
    const auto &lattice = air.lattice();
    auto &mask = water_solid_mask_[static_cast<std::size_t>(lvl)];
    mask.resize(lattice.size(), 0);
    // Protect the base channel walls and the fine prolongation boundary shell.
    constexpr int fine_margin = 2;
    const int x_margin = lvl == 0 ? 0 : fine_margin;
    const int yz_margin = lvl == 0 ? 1 : fine_margin;
    for (int k = yz_margin; k < lattice.nz - yz_margin; ++k) {
      for (int j = yz_margin; j < lattice.ny - yz_margin; ++j) {
        for (int i = x_margin; i < lattice.nx - x_margin; ++i) {
          const auto local = transform.point_to_local(
              lattice.position(i, j, k, {half_cell, half_cell, half_cell}));
          std::array<int, 3> cell{};
          bool inside = true;
          for (int axis = 0; axis < 3; ++axis) {
            const float coordinate =
                (local[axis] - main_lattice_.origin[axis]) /
                main_lattice_.spacing;
            if (!(coordinate >= 0 && coordinate < water_extent[axis])) {
              inside = false;
              break;
            }
            cell[axis] = static_cast<int>(coordinate);
          }
          const auto [ci, cj, ck] = cell;
          auto &water_solid = mask[lattice.index(i, j, k)];
          if (inside && grid.cell_types[main_lattice_.index(ci, cj, ck)] ==
                            flip::CellType::fluid) {
            if (!water_solid &&
                air.cell_state(i, j, k) == lbm::CellState::solid)
              continue;
            const auto velocity = transform.vector_to_world({
                half_cell * (grid.velocity.u(ci, cj, ck) +
                             grid.velocity.u(ci + 1, cj, ck)),
                half_cell * (grid.velocity.v(ci, cj, ck) +
                             grid.velocity.v(ci, cj + 1, ck)),
                half_cell * (grid.velocity.w(ci, cj, ck) +
                             grid.velocity.w(ci, cj, ck + 1)),
            });
            const double speed =
                std::hypot(double(velocity[0]), velocity[1], velocity[2]);
            const double scale =
                speed > max_wall_ms ? max_wall_ms / speed : 1.0;
            air.set_solid(i, j, k,
                          {scale * velocity[0], scale * velocity[1],
                           scale * velocity[2]});
            water_solid = 1;
          } else if (water_solid) {
            air.refill_fluid_cell(i, j, k);
            water_solid = 0;
          }
        }
      }
    }
  }
}

void WindWaterfallSimulation::apply_air_drag_to_cube(float dt) {
  if (options_.drag_coefficient <= 0.0f) return;
  const int outlet_idx = outlet_domain_index();
  for (int d = 0; d < outlet_idx; ++d) {
    const auto &spec = chimera_.spec(d);
    const auto &lat = spec.lattice;
    const float h = lat.spacing;
    const float phi_limit = -surface_phi_band_cells * h;
    auto &p = chimera_.domain(d).particles;
    const auto &phi = chimera_.domain(d).grid.phi;

    for (std::size_t idx = 0; idx < p.size(); ++idx) {
      const int ci = std::clamp(
          static_cast<int>((p.x[idx] - lat.origin[0]) / h), 0, lat.nx - 1);
      const int cj = std::clamp(
          static_cast<int>((p.y[idx] - lat.origin[1]) / h), 0, lat.ny - 1);
      const int ck = std::clamp(
          static_cast<int>((p.z[idx] - lat.origin[2]) / h), 0, lat.nz - 1);
      if (phi(ci, cj, ck) < phi_limit) continue;

      const auto world_pos =
          spec.transform.point_to_world({p.x[idx], p.y[idx], p.z[idx]});
      std::array<float, 3> u_air_world{};
      if (!sample_active_air(air_, world_pos, u_air_world)) continue;
      const auto u_air = spec.transform.vector_to_local(u_air_world);
      const float rel_x = u_air[0] - p.vx[idx];
      const float rel_y = u_air[1] - p.vy[idx];
      const float rel_z = u_air[2] - p.vz[idx];
      const float rel_speed =
          std::sqrt(rel_x * rel_x + rel_y * rel_y + rel_z * rel_z);
      const float factor = options_.drag_coefficient * rel_speed * dt;
      const float alpha = factor / (1.0f + factor);
      p.vx[idx] += alpha * rel_x;
      p.vy[idx] += alpha * rel_y;
      p.vz[idx] += alpha * rel_z;
    }
  }
}

void WindWaterfallSimulation::update_spray(float dt) {
  const auto &options = options_.spray;
  if (options.max_particles == 0) {
    spray_.clear();
    return;
  }
  const auto &air_lattice = air_.level(0).lattice();
  const auto upper = lattice_upper(air_lattice);
  const auto &main_transform = chimera_.spec(0).transform;
  const auto below_funnel = [&](std::array<float, 3> position) {
    const auto local = main_transform.point_to_local(position);
    return local[1] <=
           funnel_floor_y(main_lattice_,
                          std::max(0.0f, options_.funnel_left_height_m),
                          local[0]);
  };

  // Existing droplets use the just-advanced air field. Fine mist droplets
  // bounce off the sloped funnel with physical restitution (converting downward
  // waterfall impact into upward/outward spray) and are carried by LBM air
  // updrafts rather than being deleted on contact.
  const float h_left = std::max(0.0f, options_.funnel_left_height_m);
  auto spray_box_min = air_lattice.origin;
  // When a sloped funnel is active, relax the bottom air-box clamp during
  // advection so droplets impact the funnel with their true downward velocity
  // before restitution is applied.
  if (h_left > 0.0f) spray_box_min[1] -= 1.0f;
  spray::advect_spray(
      spray_, dt, options.gravity_ms2, options.drag_coefficient,
      [this](auto position, auto &velocity) {
        return sample_active_air(air_, position, velocity);
      },
      spray_box_min, upper, /*use_schiller_naumann=*/true);

  if (h_left > 0.0f) {
    constexpr float kFunnelSprayRestitution = 0.55f;
    const float lx = main_lattice_.nx * main_lattice_.spacing;
    const float inv_len = 1.0f / std::sqrt(lx * lx + h_left * h_left);
    const float nx_f = h_left * inv_len;
    const float ny_f = lx * inv_len;
    for (std::size_t i = 0; i < spray_.size(); ++i) {
      const auto lp = main_transform.point_to_local(
          {spray_.x[i], spray_.y[i], spray_.z[i]});
      const float y_floor = funnel_floor_y(main_lattice_, h_left, lp[0]);
      if (lp[1] <= y_floor) {
        const auto wp =
            main_transform.point_to_world({lp[0], y_floor + 1e-4f, lp[2]});
        spray_.x[i] = wp[0];
        spray_.y[i] = wp[1];
        spray_.z[i] = wp[2];
        auto lv = main_transform.vector_to_local(
            {spray_.vx[i], spray_.vy[i], spray_.vz[i]});
        const float vn = lv[0] * nx_f + lv[1] * ny_f;
        if (vn < 0.0f) {
          lv[0] -= (1.0f + kFunnelSprayRestitution) * vn * nx_f;
          lv[1] -= (1.0f + kFunnelSprayRestitution) * vn * ny_f;
          const auto wv = main_transform.vector_to_world(lv);
          spray_.vx[i] = wv[0];
          spray_.vy[i] = wv[1];
          spray_.vz[i] = wv[2];
        }
      }
    }
  }

  std::size_t survivors = 0;
  spray_.erase_if([&](std::size_t) {
    if (survivors == options.max_particles) return true;
    ++survivors;
    return false;
  });

  // Rotate through marker indices without random state. New droplets start at
  // age zero on the updated surface and move in the next coupling window.
  constexpr std::size_t spawn_stride = 16;
  constexpr std::uint32_t lifetime_hash_multiplier = 2654435761u;
  const std::size_t frame = spray_step_++;
  for (int d = 0; d < outlet_domain_index(); ++d) {
    const auto &spec = chimera_.spec(d);
    const auto &water = chimera_.domain(d);
    const auto &p = water.particles;
    for (std::size_t i = frame % spawn_stride; i < p.size();
         i += spawn_stride) {
      if (spray_.size() == options.max_particles) return;
      const std::array velocity{p.vx[i], p.vy[i], p.vz[i]};
      if (std::hypot(velocity[0], velocity[1], velocity[2]) <=
          options.spawn_speed_threshold_ms)
        continue;
      const std::array position{p.x[i], p.y[i], p.z[i]};
      if (!has_adjacent_air(water.grid, position)) continue;
      const auto world_pos = spec.transform.point_to_world(position);
      if (!inside_box(world_pos, air_lattice.origin, upper) ||
          below_funnel(world_pos))
        continue;
      const auto hash =
          static_cast<std::uint32_t>(i + frame + d) * lifetime_hash_multiplier;
      const auto hash_r = hash * 1664525u + 1013904223u;
      const float lifetime_fraction = static_cast<float>(
          double(hash) / std::numeric_limits<std::uint32_t>::max());
      const float radius_fraction = static_cast<float>(
          double(hash_r) / std::numeric_limits<std::uint32_t>::max());
      // Physical waterfall droplet size spectrum: ~70% fine aerosol mist
      // (35-85 um, Stokes terminal velocity ~0.04-0.2 m/s) that rides LBM air
      // updraft vortices, and ~30% heavier splash droplets (0.4-1.2 mm) that
      // arc and bounce off the funnel.
      constexpr float kMistFraction = 0.70f;
      constexpr float kMistMinRadiusM = 35.0e-6f;
      constexpr float kMistMaxRadiusM = 85.0e-6f;
      constexpr float kSplashMinRadiusM = 0.4e-3f;
      constexpr float kSplashMaxRadiusM = 1.2e-3f;
      const float droplet_radius_m =
          radius_fraction < kMistFraction
              ? std::lerp(kMistMinRadiusM, kMistMaxRadiusM,
                          radius_fraction / kMistFraction)
              : std::lerp(
                    kSplashMinRadiusM, kSplashMaxRadiusM,
                    (radius_fraction - kMistFraction) / (1.0f - kMistFraction));
      // Ihmsen et al. (2012): spawned droplets inherit the exact local fluid
      // velocity with no arbitrary force; upward mist arises physically from
      // funnel bounce and Schiller-Naumann entrainment in LBM air updrafts.
      spray_.append(world_pos, spec.transform.vector_to_world(velocity),
                    droplet_radius_m,
                    std::lerp(options.min_lifetime_s, options.max_lifetime_s,
                              lifetime_fraction));
    }
  }
}

double WindWaterfallSimulation::step(float target_dt) {
  options_.spray.validate();
  const double window_dt = (target_dt > 0.0f && std::isfinite(target_dt))
                               ? static_cast<double>(target_dt)
                               : static_cast<double>(flip_dt_);
  // 1. Mach-adaptive LBM acoustic rescaling with hysteresis: halve dt_lbm
  //     (doubling c_s and LBM substeps) if Ma exceeds kLbmScaleDownMach while
  //     tau_plus remains safely above kLbmMinTauPlus, and double back after
  //     kLbmCalmHysteresisFrames calm steps.
  constexpr double kLbmScaleDownMach = 0.16;
  constexpr double kLbmScaleUpMach = 0.05;
  constexpr double kLbmMinTauPlus = 0.51;
  constexpr int kMaxLbmDtHalvings = 2;
  constexpr int kLbmCalmHysteresisFrames = 20;
  const double cur_mach =
      air_.diagnostics().max_speed_lb * std::sqrt(lbm::inv_cs_squared);
  const double cur_lbm_dt = air_.level(0).units().dt_s;
  if (cur_mach > kLbmScaleDownMach && lbm_dt_halvings_ < kMaxLbmDtHalvings) {
    lbm::LbmUnits candidate = air_.level(0).units();
    candidate.dt_s = 0.5 * cur_lbm_dt;
    if (candidate.tau_plus() >= kLbmMinTauPlus) {
      air_.rescale_dt(candidate.dt_s);
      time_coordinator_.set_fixed_dt(lbm_node_id_, candidate.dt_s);
      ++lbm_dt_halvings_;
    }
    lbm_calm_frames_ = 0;
  } else if (cur_mach < kLbmScaleUpMach && lbm_dt_halvings_ > 0) {
    if (++lbm_calm_frames_ >= kLbmCalmHysteresisFrames) {
      const double next_dt = 2.0 * cur_lbm_dt;
      air_.rescale_dt(next_dt);
      time_coordinator_.set_fixed_dt(lbm_node_id_, next_dt);
      --lbm_dt_halvings_;
      lbm_calm_frames_ = 0;
    }
  } else {
    lbm_calm_frames_ = 0;
  }

  // 2. Negotiate synchronized substeps between fixed-dt LBM and adaptive FLIP.
  constexpr float kFlipCflTarget = 0.8f;
  double flip_desired_dt = window_dt;
  for (std::size_t d = 0; d < chimera_.domain_count(); ++d) {
    flip_desired_dt = std::min(
        flip_desired_dt,
        static_cast<double>(
            chimera_.domain(static_cast<int>(d)).cfl_dt(kFlipCflTarget)));
  }
  const auto plan = time_coordinator_.plan_window(
      sim_time_s_, window_dt,
      {sim::sync::StepProposal{0.0}, sim::sync::StepProposal{flip_desired_dt}});
  const auto &lbm_plan =
      plan.participants[static_cast<std::size_t>(lbm_node_id_)];
  const auto &flip_plan =
      plan.participants[static_cast<std::size_t>(flip_node_id_)];
  last_lbm_substeps_ = lbm_plan.substeps;
  last_flip_substeps_ = flip_plan.substeps;
  last_flip_step_dt_s_ = flip_plan.step_dt_s;
  last_substep_cap_hit_ = plan.any_substep_cap_hit;

  // 3. Sync water obstacles to LBM air and subcycle LBM air.
  sync_cube_water_to_air();
  for (int s = 0; s < lbm_plan.substeps; ++s)
    air_.step(options_.wind_accel_ms2);

  // 4. Apply aerodynamic wind drag onto free-surface water markers.
  apply_air_drag_to_cube(static_cast<float>(plan.window.duration_seconds()));

  // 5. Advance the Chimera water system over the negotiated adaptive substeps.
  last_chimera_converged_ = true;
  for (int s = 0; s < flip_plan.substeps; ++s) {
    const auto cstats =
        chimera_.step_window(static_cast<float>(flip_plan.step_dt_s));
    last_chimera_converged_ = last_chimera_converged_ && cstats.converged;
  }
  sim_time_s_ = plan.window.end_seconds;

  // Optional funnel floor in the first water domain's local frame, falling
  // from its left wall toward the outlet.
  if (options_.funnel_left_height_m > 0.0f) {
    const float lx = main_lattice_.nx * main_lattice_.spacing;
    const float h_left = options_.funnel_left_height_m;
    const float inv_len = 1.0f / std::sqrt(lx * lx + h_left * h_left);
    // Outward unit normal pointing into the fluid above y = oy + h_left * (1 -
    // (x - ox)/lx)
    const float nx_f = h_left * inv_len;
    const float ny_f = lx * inv_len;
    const auto &main_transform = chimera_.spec(0).transform;
    const int outlet_idx = outlet_domain_index();
    for (int d = 0; d < outlet_idx; ++d) {
      const auto &xform = chimera_.spec(d).transform;
      auto &p = chimera_.domain(d).particles;
      for (std::size_t idx = 0; idx < p.size(); ++idx) {
        const auto main_pos = main_transform.point_to_local(
            xform.point_to_world({p.x[idx], p.y[idx], p.z[idx]}));
        const float y_floor =
            funnel_floor_y(main_lattice_, h_left, main_pos[0]);
        if (main_pos[1] < y_floor) {
          const auto lp = xform.point_to_local(main_transform.point_to_world(
              {main_pos[0], y_floor, main_pos[2]}));
          p.x[idx] = lp[0];
          p.y[idx] = lp[1];
          p.z[idx] = lp[2];
          auto main_velocity = main_transform.vector_to_local(
              xform.vector_to_world({p.vx[idx], p.vy[idx], p.vz[idx]}));
          const float vn = main_velocity[0] * nx_f + main_velocity[1] * ny_f;
          if (vn < 0.0f) {
            main_velocity[0] -= vn * nx_f;
            main_velocity[1] -= vn * ny_f;
            const auto lv = xform.vector_to_local(
                main_transform.vector_to_world(main_velocity));
            p.vx[idx] = lv[0];
            p.vy[idx] = lv[1];
            p.vz[idx] = lv[2];
          }
        }
      }
    }
  }

  update_spray(static_cast<float>(plan.window.duration_seconds()));

  // Drain markers reaching the sink at the end of the outlet pipe.
  total_drained_ += sim::drain_particles(
      chimera_.domain(outlet_domain_index()).particles, sink_);
  // Credit the LBM ticks that define the synchronized window. This avoids
  // subtracting absolute timestamps and includes the new markers in the next
  // window's CFL estimate.
  emit_accumulator_s_ += lbm_plan.substeps * air_.level(0).units().dt_s;
  while (emit_accumulator_s_ >= flip_dt_) {
    total_emitted_ +=
        sim::emit_particles(chimera_.domain(0).particles, source_);
    emit_accumulator_s_ -= flip_dt_;
  }
  return plan.window.duration_seconds();
}

WindWaterDiagnostics WindWaterfallSimulation::diagnostics() const {
  WindWaterDiagnostics out;
  for (std::size_t d = 0; d < chimera_.domain_count(); ++d) {
    const auto wd = chimera_.domain(static_cast<int>(d)).diagnostics();
    out.max_water_speed_ms = std::max(out.max_water_speed_ms, wd.max_speed);
    out.max_water_divergence =
        std::max(out.max_water_divergence, wd.max_abs_divergence);
  }
  const auto a = air_.diagnostics();
  out.max_air_speed_ms = a.max_speed_ms;
  out.max_air_mach = a.max_speed_lb * std::sqrt(lbm::inv_cs_squared);
  out.water_particles = chimera_.total_particles();
  out.air_cells = a.fluid_cells;
  const auto &vx0 = chimera_.domain(0).particles.vx;
  if (!vx0.empty()) {
    double sum_vx = 0.0;
    for (float vx : vx0) sum_vx += vx;
    out.mean_water_vx_ms = sum_vx / double(vx0.size());
  }
  return out;
}

sim::sync::StabilityStatus WindWaterfallSimulation::stability() const {
  const auto d = diagnostics();
  double max_cfl = 0.0;
  for (std::size_t i = 0; i < chimera_.domain_count(); ++i) {
    max_cfl = std::max(max_cfl,
                       static_cast<double>(chimera_.domain(static_cast<int>(i))
                                               .cfl_number(static_cast<float>(
                                                   last_flip_step_dt_s_))));
  }
  auto status = sim::sync::evaluate_stability(
      max_cfl, d.max_air_mach, air_.level(0).units().tau_plus(),
      last_flip_substeps_,
      time_coordinator_.participant(flip_node_id_).max_substeps,
      last_lbm_substeps_, last_substep_cap_hit_);
  if (!last_chimera_converged_) {
    if (status.level == sim::sync::StabilityLevel::ok) {
      status.level = sim::sync::StabilityLevel::warning;
      status.message = "Chimera coupling did not converge";
    } else {
      status.message += " | Chimera coupling did not converge";
    }
  }
  return status;
}

}  // namespace coupling
