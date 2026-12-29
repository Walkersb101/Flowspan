#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "flip/simulation.hpp"
#include "lbm/solver.hpp"
#include "sim/export.hpp"
#include "sim/mesh_collider.hpp"
#include "sim/source_sink.hpp"
#include "spray/mist_field.hpp"
#include "spray/spray.hpp"
#include "spray/whitewater.hpp"
#include "sync/time_coordinator.hpp"

namespace {

std::string frame_filename(const std::string &prefix, int frame) {
  std::ostringstream os;
  os << prefix << '_' << std::setw(4) << std::setfill('0') << frame << ".ply";
  return os.str();
}

bool sample_active_lbm_air(const lbm::LbmSolver &air,
                           std::array<float, 3> world_pos,
                           std::array<float, 3> &out_vel) {
  const auto &lat = air.lattice();
  const float h = lat.spacing;
  const float fx = (world_pos[0] - lat.origin[0]) / h - 0.5f;
  const float fy = (world_pos[1] - lat.origin[1]) / h - 0.5f;
  const float fz = (world_pos[2] - lat.origin[2]) / h - 0.5f;
  const int i0 = static_cast<int>(std::floor(fx));
  const int j0 = static_cast<int>(std::floor(fy));
  const int k0 = static_cast<int>(std::floor(fz));
  const float tx = fx - static_cast<float>(i0);
  const float ty = fy - static_cast<float>(j0);
  const float tz = fz - static_cast<float>(k0);

  double w_sum = 0.0;
  double vx = 0.0, vy = 0.0, vz = 0.0;
  for (int dz = 0; dz <= 1; ++dz) {
    const int k = k0 + dz;
    if (k < 0 || k >= lat.nz) continue;
    const double wz = dz == 0 ? (1.0 - tz) : tz;
    for (int dy = 0; dy <= 1; ++dy) {
      const int j = j0 + dy;
      if (j < 0 || j >= lat.ny) continue;
      const double wy = dy == 0 ? (1.0 - ty) : ty;
      for (int dx = 0; dx <= 1; ++dx) {
        const int i = i0 + dx;
        if (i < 0 || i >= lat.nx) continue;
        if (air.cell_state(i, j, k) != lbm::CellState::fluid) continue;
        const double wx = dx == 0 ? (1.0 - tx) : tx;
        const double w = wx * wy * wz;
        const auto u = air.velocity_ms(i, j, k);
        vx += w * u[0];
        vy += w * u[1];
        vz += w * u[2];
        w_sum += w;
      }
    }
  }
  if (w_sum <= 1.0e-8) return false;
  out_vel = {static_cast<float>(vx / w_sum), static_cast<float>(vy / w_sum),
             static_cast<float>(vz / w_sum)};
  return true;
}

}  // namespace

int main(int argc, char **argv) {
  std::filesystem::path collider_path;
  std::filesystem::path out_dir = "build/waterfall_cache";
  std::string preset = "fast";
  int frames = 120;
  int export_stride = 0;  // 0 = default (30 in fast, final-only in hero)
  int export_start = 1;
  float frame_dt = 1.0f / 60.0f;
  double wind_x = 1.8;

  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--collider") == 0 && i + 1 < argc) {
      collider_path = argv[++i];
    } else if (std::strcmp(argv[i], "--out-dir") == 0 && i + 1 < argc) {
      out_dir = argv[++i];
    } else if (std::strcmp(argv[i], "--preset") == 0 && i + 1 < argc) {
      preset = argv[++i];
    } else if (std::strcmp(argv[i], "--frames") == 0 && i + 1 < argc) {
      frames = std::max(1, std::atoi(argv[++i]));
    } else if (std::strcmp(argv[i], "--export-stride") == 0 && i + 1 < argc) {
      export_stride = std::max(0, std::atoi(argv[++i]));
    } else if (std::strcmp(argv[i], "--export-start") == 0 && i + 1 < argc) {
      export_start = std::max(1, std::atoi(argv[++i]));
    } else if (std::strcmp(argv[i], "--dt") == 0 && i + 1 < argc) {
      frame_dt = std::max(0.001f, std::strtof(argv[++i], nullptr));
    } else if (std::strcmp(argv[i], "--wind-x") == 0 && i + 1 < argc) {
      wind_x = std::strtod(argv[++i], nullptr);
    }
  }

  std::filesystem::create_directories(out_dir);

  const bool is_hero = (preset == "hero");
  // Widened FLIP water domain (1.44 m wide in Z so the plunge pool fills the
  // visible pond without straight side-wall clipping) paired with a 2:1 coarser
  // LBM air & mist domain. Trimming unused headroom above the cliff lip keeps
  // memory and runtime balanced.
  // - fast: 160x76x96 FLIP (h=0.015 m), 80x38x48 LBM (h=0.030 m)
  // - hero: 320x152x192 FLIP (h=0.0075 m), 160x76x96 LBM (h=0.015 m)
  const float h_water = is_hero ? 0.0075f : 0.015f;
  const float h_air = 2.0f * h_water;
  const std::array<float, 3> domain_origin{0.0f, 0.0f, -0.32f};
  const sim::Lattice3D water_domain(is_hero ? 320 : 160, is_hero ? 152 : 76,
                                    is_hero ? 192 : 96, h_water, domain_origin);
  const sim::Lattice3D air_domain(is_hero ? 160 : 80, is_hero ? 76 : 38,
                                  is_hero ? 96 : 48, h_air, domain_origin);
  const std::array<float, 3> box_min = water_domain.origin;
  const std::array<float, 3> box_max{
      water_domain.origin[0] + water_domain.nx * h_water,
      water_domain.origin[1] + water_domain.ny * h_water,
      water_domain.origin[2] + water_domain.nz * h_water,
  };

  std::unique_ptr<sim::MeshCollider> collider;
  if (!collider_path.empty()) {
    const auto mesh = sim::load_mesh_obj(collider_path);
    collider = std::make_unique<sim::MeshCollider>(mesh, water_domain);
    std::cout << "Loaded collider OBJ: " << collider_path << " ("
              << mesh.vertices.size() << " verts, " << mesh.triangles.size()
              << " tris) | preset=" << preset << "\n";
  }

  // 1. FLIP/APIC water solver with vorticity confinement.
  flip::Simulation water(water_domain);
  water.transfer_mode = flip::TransferMode::apic;
  water.vorticity_confinement = 4.2f;
  water.gravity = {0.0f, -9.81f, 0.0f};
  const std::size_t max_water = is_hero ? 4200000u : 900000u;
  water.particles.reserve(max_water);

  // Pre-seed a basin-conforming circular/jagged plunge pool below the calm
  // pond waterline (y <= 0.17 m) so jets crash into real water without leaving
  // a rectangular slab protruding above the far pond.
  const sim::ParticleSource pool_seed{
      {1.02f, 0.06f, -0.18f},
      {0.96f, 0.11f, 1.16f},
      is_hero ? std::array<int, 3>{88, 16, 96} : std::array<int, 3>{44, 8, 48},
      {0.05f, 0.0f, 0.0f},
      max_water,
  };
  sim::emit_particles(water.particles, pool_seed);
  // Trim the box seed to an organic circular basin footprint.
  {
    auto &wp = water.particles;
    std::size_t write = 0;
    for (std::size_t i = 0; i < wp.size(); ++i) {
      const float dx = wp.x[i] - 1.42f;
      const float dz = wp.z[i] - 0.40f;
      const float ang = std::atan2(dz, dx);
      const float r_lim = 0.68f + 0.08f * std::sin(3.0f * ang);
      if (dx * dx + dz * dz <= r_lim * r_lim) {
        if (write != i) {
          wp.x[write] = wp.x[i];
          wp.y[write] = wp.y[i];
          wp.z[write] = wp.z[i];
          wp.vx[write] = wp.vx[i];
          wp.vy[write] = wp.vy[i];
          wp.vz[write] = wp.vz[i];
        }
        ++write;
      }
    }
    wp.resize(write);
  }

  // Gentle low-amplitude sine ebb-and-flow + subtle lateral instability (never
  // rhythmic bursts) so the waterfall flows continuously and shifts
  // organically.
  const sim::ParticleSource river_source{
      {0.10f, 0.92f, 0.16f},
      {0.030f, 0.11f, 0.48f},
      is_hero ? std::array<int, 3>{10, 16, 48} : std::array<int, 3>{5, 8, 24},
      {1.40f, 0.0f, 0.0f},
      max_water,
  };
  // Pre-fill the upper river channel at t=0 so steady flow establishes quickly.
  const sim::ParticleSource river_prefill{
      {0.08f, 0.92f, 0.16f},
      {0.72f, 0.10f, 0.48f},
      is_hero ? std::array<int, 3>{96, 14, 48} : std::array<int, 3>{48, 7, 24},
      {1.35f, 0.0f, 0.0f},
      max_water,
  };
  sim::emit_particles(water.particles, river_prefill);
  // Perimeter level-keeping sinks near outer pond edges so water never piles
  // up against straight domain walls.
  const sim::ParticleSink river_sink_front{
      {2.16f, 0.18f, -0.32f},
      {0.24f, 0.50f, 1.44f},
  };
  const sim::ParticleSink river_sink_left{
      {1.00f, 0.18f, -0.32f},
      {1.40f, 0.50f, 0.12f},
  };
  const sim::ParticleSink river_sink_right{
      {1.00f, 0.18f, 1.00f},
      {1.40f, 0.50f, 0.12f},
  };

  // 2. LBM air solver (TRT + Smagorinsky LES) on 2:1 coarser air_domain.
  lbm::LbmUnits air_units;
  air_units.dx_m = h_air;
  air_units.dt_s = is_hero ? (1.0 / 1440.0) : (1.0 / 720.0);
  air_units.kinematic_viscosity_m2_s = 0.018;
  air_units.smagorinsky_cs = 0.15;
  lbm::LbmSolver air(air_domain, air_units);

  std::vector<std::uint8_t> static_solid(air_domain.size(), 0);
  for (int k = 0; k < air_domain.nz; ++k) {
    for (int j = 0; j < air_domain.ny; ++j) {
      for (int i = 0; i < air_domain.nx; ++i) {
        const std::array<float, 3> p{
            air_domain.origin[0] + (i + 0.5f) * h_air,
            air_domain.origin[1] + (j + 0.5f) * h_air,
            air_domain.origin[2] + (k + 0.5f) * h_air,
        };
        const bool wall = (j == 0 || j == air_domain.ny - 1 || k == 0 ||
                           k == air_domain.nz - 1) ||
                          (collider && collider->is_inside(p));
        if (wall) {
          air.set_solid(i, j, k);
          static_solid[air_domain.index(i, j, k)] = 1;
        }
      }
    }
  }

  // 3. Schiller-Naumann ballistic spray + Eulerian volumetric mist field.
  spray::SprayParticles spray;
  spray::SprayOptions spray_opts;
  spray_opts.max_particles = is_hero ? 40000 : 18000;
  spray_opts.spawn_speed_threshold_ms = 1.6f;
  spray_opts.min_lifetime_s = 0.5f;
  spray_opts.max_lifetime_s = 1.6f;

  spray::MistOptions mist_opts;
  mist_opts.settling_speed_ms = 0.10f;
  mist_opts.dissipation_rate_s = 0.80f;
  mist_opts.diffusion_m2_s = 0.0015f;
  spray::MistField mist(air_domain, mist_opts);
  std::vector<float> mist_deposit_cell(air_domain.size(), 0.0f);

  // 3b. Ihmsen-style Lagrangian whitewater foam & rising bubble particles.
  spray::WhitewaterFoam foam;
  spray::WhitewaterOptions foam_opts;
  foam_opts.max_particles = is_hero ? 250000 : 50000;
  foam_opts.min_radius_m = is_hero ? 0.0010f : 0.0015f;
  foam_opts.max_radius_m = is_hero ? 0.0026f : 0.0036f;
  foam.reserve(foam_opts.max_particles);

  // 4. TimeCoordinator aligning LBM fixed acoustic step and adaptive FLIP CFL.
  sim::sync::TimeCoordinator coord;
  const int lbm_id = coord.add_participant(sim::sync::ParticipantSpec{
      .name = "lbm_air",
      .fixed_step = true,
      .fixed_dt_s = air_units.dt_s,
      .max_substeps = 32,
  });
  const int flip_id = coord.add_participant(sim::sync::ParticipantSpec{
      .name = "flip_water",
      .fixed_step = false,
      .max_substeps = 16,
  });
  coord.add_coupling(lbm_id, flip_id,
                     sim::sync::CouplingPolicy::rendezvous_at_window);

  double sim_time = 0.0;
  double emit_accum = 0.0;
  constexpr double emit_interval = 0.004;
  std::uint32_t jitter_seed = 1337u;
  auto next_rand = [&]() -> float {
    jitter_seed = jitter_seed * 1664525u + 1013904223u;
    return static_cast<float>(jitter_seed >> 8) * (1.0f / 16777216.0f) - 0.5f;
  };

  for (int frame = 1; frame <= frames; ++frame) {
    const double flip_cfl_dt = static_cast<double>(water.cfl_dt(0.8f));
    const auto plan = coord.plan_window(
        sim_time, static_cast<double>(frame_dt),
        {sim::sync::StepProposal{0.0}, sim::sync::StepProposal{flip_cfl_dt}});
    const double actual_dt = plan.window.duration_seconds();
    const auto &lbm_plan = plan.participants[static_cast<std::size_t>(lbm_id)];
    const auto &flip_plan =
        plan.participants[static_cast<std::size_t>(flip_id)];

    // Emit upper river water with a gentle low-amplitude sine ebb-and-flow
    // (±14% lateral modulation + ±6% slow discharge breath) so the stream
    // shifts and destabilizes organically without rhythmic bursts.
    emit_accum += actual_dt;
    while (emit_accum >= emit_interval) {
      const std::size_t before = water.particles.size();
      sim::emit_particles(water.particles, river_source);
      const float t_cur = static_cast<float>(sim_time);
      const float ebb = 1.0f + 0.06f * std::sin(1.6f * t_cur);
      for (std::size_t idx = before; idx < water.particles.size(); ++idx) {
        const float z = water.particles.z[idx];
        const float mod =
            ebb * (1.0f + 0.09f * std::sin(3.8f * z + 0.9f * t_cur) +
                   0.05f * std::cos(8.5f * z - 1.3f * t_cur + 0.7f));
        const float cross_vz =
            0.10f * std::sin(6.0f * z + 1.1f * t_cur) - 0.08f * (z - 0.40f);
        water.particles.x[idx] += next_rand() * h_water;
        water.particles.y[idx] += next_rand() * h_water;
        water.particles.z[idx] += next_rand() * h_water;
        water.particles.vx[idx] = 1.40f * mod + next_rand() * 0.16f;
        water.particles.vy[idx] += next_rand() * 0.12f;
        water.particles.vz[idx] = cross_vz + next_rand() * 0.14f;
      }
      emit_accum -= emit_interval;
    }

    // Two-way momentum coupling: transfer falling-water drag into the LBM air
    // via mass-conserving per-cell Guo forcing (drives a physical waterfall
    // downdraft that hits the plunge pool and spreads outward along the base).
    air.clear_cell_accels();
    constexpr double kInterphaseDragRate = 18.0;  // s^-1
    constexpr double kMaxCouplingAccel = 40.0;    // m/s^2 (Mach-safe)
    for (int k = 1; k < air_domain.nz - 1; ++k) {
      for (int j = 1; j < air_domain.ny - 1; ++j) {
        for (int i = 0; i < air_domain.nx; ++i) {
          const auto idx = air_domain.index(i, j, k);
          if (static_solid[idx]) continue;
          double wx = 0.0, wy = 0.0, wz = 0.0;
          int wet_count = 0;
          for (int dk = 0; dk < 2; ++dk) {
            for (int dj = 0; dj < 2; ++dj) {
              for (int di = 0; di < 2; ++di) {
                const int wi = 2 * i + di;
                const int wj = 2 * j + dj;
                const int wk = 2 * k + dk;
                const auto widx = water_domain.index(wi, wj, wk);
                if (water.grid.cell_types[widx] == flip::CellType::fluid) {
                  wx += 0.5 * (water.grid.velocity.u(wi, wj, wk) +
                               water.grid.velocity.u(wi + 1, wj, wk));
                  wy += 0.5 * (water.grid.velocity.v(wi, wj, wk) +
                               water.grid.velocity.v(wi, wj + 1, wk));
                  wz += 0.5 * (water.grid.velocity.w(wi, wj, wk) +
                               water.grid.velocity.w(wi, wj, wk + 1));
                  ++wet_count;
                }
              }
            }
          }
          if (wet_count > 0) {
            const double inv_c = 1.0 / static_cast<double>(wet_count);
            const auto u_air = air.velocity_ms(i, j, k);
            const double vol_frac = static_cast<double>(wet_count) / 8.0;
            const double gain = kInterphaseDragRate * vol_frac;
            double ax = gain * (wx * inv_c - u_air[0]);
            double ay = gain * (wy * inv_c - u_air[1]);
            double az = gain * (wz * inv_c - u_air[2]);
            const double a_mag = std::sqrt(ax * ax + ay * ay + az * az);
            if (a_mag > kMaxCouplingAccel) {
              const double s = kMaxCouplingAccel / a_mag;
              ax *= s;
              ay *= s;
              az *= s;
            }
            air.set_cell_accel(i, j, k, {ax, ay, az});
          }
        }
      }
    }

    // Advance LBM air with Mach-safe wind taper and track post-substep peak Ma.
    double peak_air_mach = 0.0;
    for (int s = 0; s < lbm_plan.substeps; ++s) {
      const double cur_mach =
          air.diagnostics().max_speed_lb * std::sqrt(lbm::inv_cs_squared);
      const double headroom = std::clamp((0.24 - cur_mach) / 0.08, 0.0, 1.0);
      air.step({wind_x * headroom, 0.0, 0.0});
      const double post_mach =
          air.diagnostics().max_speed_lb * std::sqrt(lbm::inv_cs_squared);
      peak_air_mach = std::max(peak_air_mach, post_mach);
    }

    // Apply semi-implicit LBM air drag onto water markers, then advance
    // FLIP/APIC + cliff OBJ collision.
    constexpr float kWaterAirDrag = 1.8f;
    {
      auto &p = water.particles;
      for (std::size_t idx = 0; idx < p.size(); ++idx) {
        std::array<float, 3> u_air{};
        if (!sample_active_lbm_air(air, {p.x[idx], p.y[idx], p.z[idx]}, u_air))
          continue;
        const float rx = u_air[0] - p.vx[idx];
        const float ry = u_air[1] - p.vy[idx];
        const float rz = u_air[2] - p.vz[idx];
        const float rel = std::hypot(rx, ry, rz);
        const float fac = kWaterAirDrag * rel * static_cast<float>(actual_dt);
        const float alpha = fac / (1.0f + fac);
        p.vx[idx] += alpha * rx;
        p.vy[idx] += alpha * ry;
        p.vz[idx] += alpha * rz;
      }
    }
    for (int s = 0; s < flip_plan.substeps; ++s) {
      water.step(static_cast<float>(flip_plan.step_dt_s));
      if (collider) {
        auto &p = water.particles;
        constexpr float kDomainEps = 1.0e-3f;
        for (std::size_t idx = 0; idx < p.size(); ++idx) {
          // Seal upstream back-wall (x < 0.06) so water never leaks behind
          // cliff.
          if (p.x[idx] < 0.06f) {
            p.x[idx] = 0.06f;
            if (p.vx[idx] < 0.0f) p.vx[idx] = 0.0f;
          }
          if (collider->collide_particle(p.x[idx], p.y[idx], p.z[idx],
                                         p.vx[idx], p.vy[idx], p.vz[idx], 0.05f,
                                         0.08f)) {
            p.x[idx] = std::clamp(p.x[idx], 0.06f, box_max[0] - kDomainEps);
            p.y[idx] = std::clamp(p.y[idx], box_min[1] + kDomainEps,
                                  box_max[1] - kDomainEps);
            p.z[idx] = std::clamp(p.z[idx], box_min[2] + kDomainEps,
                                  box_max[2] - kDomainEps);
          }
        }
      }
    }
    sim::drain_particles(water.particles, river_sink_front);
    sim::drain_particles(water.particles, river_sink_left);
    sim::drain_particles(water.particles, river_sink_right);

    // Advance Schiller-Naumann spray & bounce off cliff OBJ.
    const auto air_sampler = [&](std::array<float, 3> pos,
                                 std::array<float, 3> &vel) {
      return sample_active_lbm_air(air, pos, vel);
    };
    spray::advect_spray(spray, static_cast<float>(actual_dt),
                        spray_opts.gravity_ms2, spray_opts.drag_coefficient,
                        air_sampler, box_min, box_max,
                        /*use_schiller_naumann=*/true);
    if (collider) {
      for (std::size_t i = 0; i < spray.size(); ++i) {
        collider->collide_particle(spray.x[i], spray.y[i], spray.z[i],
                                   spray.vx[i], spray.vy[i], spray.vz[i], 0.5f,
                                   0.05f);
      }
    }

    // Advance whitewater foam/bubbles riding on the FLIP surface & pool.
    const auto liquid_sampler = [&](std::array<float, 3> pos,
                                    std::array<float, 3> &vel) -> bool {
      const int wi =
          static_cast<int>((pos[0] - water_domain.origin[0]) / h_water);
      const int wj =
          static_cast<int>((pos[1] - water_domain.origin[1]) / h_water);
      const int wk =
          static_cast<int>((pos[2] - water_domain.origin[2]) / h_water);
      if (wi < 0 || wi >= water_domain.nx || wj < 0 || wj >= water_domain.ny ||
          wk < 0 || wk >= water_domain.nz)
        return false;
      if (water.grid.cell_types[water_domain.index(wi, wj, wk)] !=
          flip::CellType::fluid)
        return false;
      vel[0] = 0.5f * (water.grid.velocity.u(wi, wj, wk) +
                       water.grid.velocity.u(wi + 1, wj, wk));
      vel[1] = 0.5f * (water.grid.velocity.v(wi, wj, wk) +
                       water.grid.velocity.v(wi, wj + 1, wk));
      vel[2] = 0.5f * (water.grid.velocity.w(wi, wj, wk) +
                       water.grid.velocity.w(wi, wj, wk + 1));
      return true;
    };
    spray::advect_whitewater(foam, static_cast<float>(actual_dt), foam_opts,
                             liquid_sampler, box_min, box_max);
    if (collider) {
      for (std::size_t i = 0; i < foam.size(); ++i) {
        collider->collide_particle(foam.x[i], foam.y[i], foam.z[i], foam.vx[i],
                                   foam.vy[i], foam.vz[i], 0.1f, 0.05f);
      }
    }

    // Physics-based spray, whitewater foam & mist atomization (Ihmsen
    // trapped-air / wave-crest / impact velocity-difference criteria).
    std::fill(mist_deposit_cell.begin(), mist_deposit_cell.end(), 0.0f);
    const float max_cell_mist_deposit = 24.0f * static_cast<float>(actual_dt);
    const float mist_coeff = is_hero ? 16.0f : 8.0f;
    const auto &wp = water.particles;
    const std::size_t spawn_stride = is_hero ? 32 : 8;
    for (std::size_t i = static_cast<std::size_t>(frame) % spawn_stride;
         i < wp.size(); i += spawn_stride) {
      const int wi = std::clamp(
          static_cast<int>((wp.x[i] - water_domain.origin[0]) / h_water), 0,
          water_domain.nx - 1);
      const int wj = std::clamp(
          static_cast<int>((wp.y[i] - water_domain.origin[1]) / h_water), 0,
          water_domain.ny - 1);
      const int wk = std::clamp(
          static_cast<int>((wp.z[i] - water_domain.origin[2]) / h_water), 0,
          water_domain.nz - 1);
      const float gu = 0.5f * (water.grid.velocity.u(wi, wj, wk) +
                               water.grid.velocity.u(wi + 1, wj, wk));
      const float gv = 0.5f * (water.grid.velocity.v(wi, wj, wk) +
                               water.grid.velocity.v(wi, wj + 1, wk));
      const float gw = 0.5f * (water.grid.velocity.w(wi, wj, wk) +
                               water.grid.velocity.w(wi, wj, wk + 1));
      const float dv = std::hypot(wp.vx[i] - gu, wp.vy[i] - gv, wp.vz[i] - gw);
      const float plunge_decel = std::max(0.0f, gv - wp.vy[i]);
      const float impact_energy = dv + 0.8f * plunge_decel;
      const float speed = std::hypot(wp.vx[i], wp.vy[i], wp.vz[i]);

      // Detect free-surface crest / tumbling aeration (fluid cell adjacent to
      // air with high speed or shear).
      const bool on_surface =
          (wi + 1 < water_domain.nx &&
           water.grid.cell_types[water_domain.index(wi + 1, wj, wk)] ==
               flip::CellType::air) ||
          (wj + 1 < water_domain.ny &&
           water.grid.cell_types[water_domain.index(wi, wj + 1, wk)] ==
               flip::CellType::air);
      // Concentrate whitewater foam on the falling waterfall & impact core
      // (reduce calm-pond speckling by requiring genuine impact/shear or
      // fast falling aeration).
      if (foam.size() < foam_opts.max_particles &&
          (impact_energy > 1.10f ||
           (on_surface && speed > 2.05f && wp.y[i] > 0.24f))) {
        const auto fhash = static_cast<std::uint32_t>(i * 2246822519u + frame);
        const float ffrac =
            static_cast<float>(fhash) /
            static_cast<float>(std::numeric_limits<std::uint32_t>::max());
        const float fr =
            std::lerp(foam_opts.min_radius_m, foam_opts.max_radius_m, ffrac);
        const float flife = std::lerp(foam_opts.min_lifetime_s,
                                      foam_opts.max_lifetime_s, ffrac);
        foam.append({wp.x[i] + next_rand() * h_water,
                     wp.y[i] + 0.35f * h_water + next_rand() * 0.5f * h_water,
                     wp.z[i] + next_rand() * h_water},
                    {wp.vx[i], wp.vy[i], wp.vz[i]}, fr, flife);
      }

      if (impact_energy < 1.15f) continue;

      // Spawn coarse ballistic splash droplets (0.4-1.2 mm) outward from
      // impact/collision sites.
      if (spray.size() < spray_opts.max_particles) {
        const auto hash = static_cast<std::uint32_t>(i * 2654435761u + frame);
        const float frac =
            static_cast<float>(hash) /
            static_cast<float>(std::numeric_limits<std::uint32_t>::max());
        const float r = std::lerp(0.4e-3f, 1.2e-3f, frac);
        spray.append({wp.x[i], wp.y[i], wp.z[i]},
                     {wp.vx[i] + 0.35f * (wp.vx[i] - gu),
                      std::max(0.3f, 0.25f * impact_energy),
                      wp.vz[i] + 0.35f * (wp.vz[i] - gw)},
                     r,
                     std::lerp(spray_opts.min_lifetime_s,
                               spray_opts.max_lifetime_s, frac));
      }

      // Deposit resolution-invariant Eulerian mist at violent impact/collision
      // sites (high velocity difference dv or plunging deceleration into pool),
      // charging the cap to the exact destination cell (y + 1.0 * h_air) so
      // mist billows above the splash pool surface.
      if (impact_energy > 1.35f && (wp.vy[i] < -0.6f || dv > 1.4f)) {
        const float dst_y = wp.y[i] + h_air;
        const int ai = std::clamp(
            static_cast<int>((wp.x[i] - air_domain.origin[0]) / h_air), 0,
            air_domain.nx - 1);
        const int aj =
            std::clamp(static_cast<int>((dst_y - air_domain.origin[1]) / h_air),
                       0, air_domain.ny - 1);
        const int ak = std::clamp(
            static_cast<int>((wp.z[i] - air_domain.origin[2]) / h_air), 0,
            air_domain.nz - 1);
        const auto aidx = air_domain.index(ai, aj, ak);
        if (!static_solid[aidx] &&
            mist_deposit_cell[aidx] < max_cell_mist_deposit) {
          const float add = std::min(
              mist_coeff * static_cast<float>(actual_dt) * impact_energy,
              max_cell_mist_deposit - mist_deposit_cell[aidx]);
          mist_deposit_cell[aidx] += add;
          mist.add_density({wp.x[i], dst_y, wp.z[i]}, add);
        }
      }
    }

    mist.step(
        static_cast<float>(actual_dt),
        [&](std::array<float, 3> pos) -> std::array<float, 3> {
          std::array<float, 3> vel{0.0f, 0.0f, 0.0f};
          sample_active_lbm_air(air, pos, vel);
          return vel;
        },
        [&](std::array<float, 3> pos) -> bool {
          return collider && collider->is_inside(pos);
        });

    sim_time = plan.window.end_seconds;

    // Write compact binary PLY for water + spray with physical radius + mist +
    // foam.
    const bool export_frame =
        (frame == frames) ||
        (export_stride > 0 ? (frame >= export_start &&
                              (frame - export_start) % export_stride == 0)
                           : (!is_hero && frame % 30 == 0));
    if (export_frame) {
      sim::write_particles_ply_binary(out_dir / frame_filename("water", frame),
                                      water.particles);
      // Export spray PLY with per-particle physical radius (m).
      {
        std::ofstream sout(out_dir / frame_filename("spray", frame),
                           std::ios::binary | std::ios::trunc);
        sout << "ply\nformat ascii 1.0\n"
             << "element vertex " << spray.size() << "\n"
             << "property float x\nproperty float y\nproperty float z\n"
             << "property float radius\nend_header\n";
        for (std::size_t i = 0; i < spray.size(); ++i) {
          sout << spray.x[i] << ' ' << spray.y[i] << ' ' << spray.z[i] << ' '
               << spray.radius[i] << '\n';
        }
      }
      mist.write_mist_ply(out_dir / frame_filename("mist", frame), 0.002f);
      spray::write_whitewater_ply_binary(
          out_dir / frame_filename("foam", frame), foam);
    }

    if (frame == 1 || frame % 20 == 0 || frame == frames) {
      double mist_below_half = 0.0;
      double mist_total = 0.0;
      for (int k = 0; k < air_domain.nz; ++k) {
        for (int j = 0; j < air_domain.ny; ++j) {
          const float y = air_domain.origin[1] + (j + 0.5f) * h_air;
          for (int i = 0; i < air_domain.nx; ++i) {
            const float d = mist.density()(i, j, k);
            mist_total += d;
            if (y < 0.50f) mist_below_half += d;
          }
        }
      }
      const double frac_low =
          mist_total > 1.0e-9 ? (100.0 * mist_below_half / mist_total) : 100.0;
      std::cout << "Frame " << frame << "/" << frames << " (t=" << std::fixed
                << std::setprecision(2) << sim_time
                << "s) | water=" << water.particles.size()
                << " | foam=" << foam.size() << " | spray=" << spray.size()
                << " | mist_mass=" << std::setprecision(3) << mist.total_mass()
                << " (" << std::setprecision(1) << frac_low << "%<0.5m)"
                << " | air_Ma=" << std::setprecision(3) << peak_air_mach
                << (peak_air_mach > 0.24 ? "[HIGH_MA]" : "")
                << " | flip_sub=" << flip_plan.substeps
                << (flip_plan.hit_substep_cap ? "[CAP]" : "") << "\n";
    }
  }
  return 0;
}
