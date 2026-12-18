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
#include "sim/mist_field.hpp"
#include "sim/source_sink.hpp"
#include "sim/spray.hpp"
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
  int frames = 120;
  float frame_dt = 1.0f / 60.0f;
  double wind_x = 1.8;

  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--collider") == 0 && i + 1 < argc) {
      collider_path = argv[++i];
    } else if (std::strcmp(argv[i], "--out-dir") == 0 && i + 1 < argc) {
      out_dir = argv[++i];
    } else if (std::strcmp(argv[i], "--frames") == 0 && i + 1 < argc) {
      frames = std::max(1, std::atoi(argv[++i]));
    } else if (std::strcmp(argv[i], "--dt") == 0 && i + 1 < argc) {
      frame_dt = std::max(0.001f, std::strtof(argv[++i], nullptr));
    } else if (std::strcmp(argv[i], "--wind-x") == 0 && i + 1 < argc) {
      wind_x = std::strtod(argv[++i], nullptr);
    }
  }

  std::filesystem::create_directories(out_dir);

  // Higher-resolution world box: 2.4 x 1.4 x 0.8 m at h = 0.035 m
  // (68 x 40 x 22 cells) for a fuller, high-detail waterfall sheet.
  constexpr float h = 0.035f;
  const sim::Lattice3D domain(68, 40, 22, h, {0.0f, 0.0f, 0.0f});
  const std::array<float, 3> box_min = domain.origin;
  const std::array<float, 3> box_max{
      domain.origin[0] + domain.nx * h,
      domain.origin[1] + domain.ny * h,
      domain.origin[2] + domain.nz * h,
  };

  std::unique_ptr<sim::MeshCollider> collider;
  if (!collider_path.empty()) {
    const auto mesh = sim::load_mesh_obj(collider_path);
    collider = std::make_unique<sim::MeshCollider>(mesh, domain);
    std::cout << "Loaded collider OBJ: " << collider_path << " ("
              << mesh.vertices.size() << " verts, " << mesh.triangles.size()
              << " tris)\n";
  }

  // 1. FLIP/APIC water solver with vorticity confinement.
  flip::Simulation water(domain);
  water.transfer_mode = flip::TransferMode::apic;
  water.vorticity_confinement = 3.5f;
  water.gravity = {0.0f, -9.81f, 0.0f};

  // Pre-seed plunge pool at base of cliff (x in [1.05, 1.55], y in [0.10,
  // 0.24]).
  const sim::ParticleSource pool_seed{
      {1.04f, 0.09f, 0.16f},
      {0.56f, 0.15f, 0.48f},
      {16, 5, 14},
      {0.1f, 0.0f, 0.0f},
      80000,
  };
  sim::emit_particles(water.particles, pool_seed);

  // Upper river stream source (wide, roaring sheet flowing across cliff ledge).
  const sim::ParticleSource river_source{
      {0.08f, 0.94f, 0.20f},
      {0.14f, 0.12f, 0.40f},
      {5, 4, 10},
      {1.25f, 0.0f, 0.0f},
      65000,
  };
  const sim::ParticleSink river_sink{
      {2.22f, 0.0f, 0.0f},
      {0.18f, 0.50f, 0.80f},
  };

  // 2. LBM air solver (TRT + Smagorinsky LES).
  lbm::LbmUnits air_units;
  air_units.dx_m = h;
  air_units.dt_s = 0.002;
  air_units.kinematic_viscosity_m2_s = 0.012;
  air_units.smagorinsky_cs = 0.15;
  lbm::LbmSolver air(domain, air_units);

  std::vector<std::uint8_t> static_solid(domain.size(), 0);
  for (int k = 0; k < domain.nz; ++k) {
    for (int j = 0; j < domain.ny; ++j) {
      for (int i = 0; i < domain.nx; ++i) {
        const std::array<float, 3> p{
            domain.origin[0] + (i + 0.5f) * h,
            domain.origin[1] + (j + 0.5f) * h,
            domain.origin[2] + (k + 0.5f) * h,
        };
        const bool wall =
            (j == 0 || j == domain.ny - 1 || k == 0 || k == domain.nz - 1) ||
            (collider && collider->is_inside(p));
        if (wall) {
          air.set_solid(i, j, k);
          static_solid[domain.index(i, j, k)] = 1;
        }
      }
    }
  }
  std::vector<std::uint8_t> water_solid(domain.size(), 0);

  // 3. Schiller-Naumann ballistic spray + Eulerian volumetric mist field.
  sim::SprayParticles spray;
  sim::SprayOptions spray_opts;
  spray_opts.max_particles = 6000;
  spray_opts.spawn_speed_threshold_ms = 1.6f;
  spray_opts.min_lifetime_s = 0.8f;
  spray_opts.max_lifetime_s = 2.2f;

  sim::MistOptions mist_opts;
  mist_opts.settling_speed_ms = 0.08f;
  mist_opts.dissipation_rate_s = 0.28f;
  mist_opts.diffusion_m2_s = 0.003f;
  sim::MistField mist(domain, mist_opts);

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
      .max_substeps = 8,
  });
  coord.add_coupling(lbm_id, flip_id,
                     sim::sync::CouplingPolicy::rendezvous_at_window);

  double sim_time = 0.0;
  double emit_accum = 0.0;
  constexpr double emit_interval = 0.008;
  constexpr double max_wall_speed_lb = 0.10;
  const double max_wall_ms =
      max_wall_speed_lb * air_units.dx_m / air_units.dt_s;

  for (int frame = 1; frame <= frames; ++frame) {
    const double flip_cfl_dt = static_cast<double>(water.cfl_dt(0.8f));
    const auto plan = coord.plan_window(
        sim_time, static_cast<double>(frame_dt),
        {sim::sync::StepProposal{0.0}, sim::sync::StepProposal{flip_cfl_dt}});
    const double actual_dt = plan.window.duration_seconds();
    const auto &lbm_plan = plan.participants[static_cast<std::size_t>(lbm_id)];
    const auto &flip_plan =
        plan.participants[static_cast<std::size_t>(flip_id)];

    // Emit upper river water at a constant rate per simulated second.
    emit_accum += actual_dt;
    while (emit_accum >= emit_interval) {
      sim::emit_particles(water.particles, river_source);
      emit_accum -= emit_interval;
    }

    // Sync moving water cells to LBM (preserving static cliff solids).
    for (int k = 1; k < domain.nz - 1; ++k) {
      for (int j = 1; j < domain.ny - 1; ++j) {
        for (int i = 0; i < domain.nx; ++i) {
          const auto idx = domain.index(i, j, k);
          if (static_solid[idx]) continue;
          if (water.grid.cell_types[idx] == flip::CellType::fluid) {
            double vx = 0.5 * (water.grid.velocity.u(i, j, k) +
                               water.grid.velocity.u(i + 1, j, k));
            double vy = 0.5 * (water.grid.velocity.v(i, j, k) +
                               water.grid.velocity.v(i, j + 1, k));
            double vz = 0.5 * (water.grid.velocity.w(i, j, k) +
                               water.grid.velocity.w(i, j, k + 1));
            const double s2 = vx * vx + vy * vy + vz * vz;
            if (s2 > max_wall_ms * max_wall_ms) {
              const double scale = max_wall_ms / std::sqrt(s2);
              vx *= scale;
              vy *= scale;
              vz *= scale;
            }
            air.set_solid(i, j, k, {vx, vy, vz});
            water_solid[idx] = 1;
          } else if (water_solid[idx]) {
            air.refill_fluid_cell(i, j, k);
            water_solid[idx] = 0;
          }
        }
      }
    }

    // Advance LBM air with Mach-safe wind taper.
    const double air_mach =
        air.diagnostics().max_speed_lb * std::sqrt(lbm::inv_cs_squared);
    const double headroom = std::clamp((0.24 - air_mach) / 0.08, 0.0, 1.0);
    for (int s = 0; s < lbm_plan.substeps; ++s) {
      air.step({wind_x * headroom, 0.0, 0.0});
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
          if (collider->collide_particle(p.x[idx], p.y[idx], p.z[idx],
                                         p.vx[idx], p.vy[idx], p.vz[idx], 0.05f,
                                         0.08f)) {
            p.x[idx] = std::clamp(p.x[idx], box_min[0] + kDomainEps,
                                  box_max[0] - kDomainEps);
            p.y[idx] = std::clamp(p.y[idx], box_min[1] + kDomainEps,
                                  box_max[1] - kDomainEps);
            p.z[idx] = std::clamp(p.z[idx], box_min[2] + kDomainEps,
                                  box_max[2] - kDomainEps);
          }
        }
      }
    }
    sim::drain_particles(water.particles, river_sink);

    // Advance Schiller-Naumann spray & bounce off cliff OBJ.
    const auto air_sampler = [&](std::array<float, 3> pos,
                                 std::array<float, 3> &vel) {
      return sample_active_lbm_air(air, pos, vel);
    };
    sim::advect_spray(spray, static_cast<float>(actual_dt),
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

    // Spawn spray + seed volumetric mist from fast waterfall impact markers.
    const auto &wp = water.particles;
    constexpr std::size_t kSpawnStride = 10;
    for (std::size_t i = static_cast<std::size_t>(frame) % kSpawnStride;
         i < wp.size(); i += kSpawnStride) {
      const float spd = std::hypot(wp.vx[i], wp.vy[i], wp.vz[i]);
      if (spd < spray_opts.spawn_speed_threshold_ms) continue;
      if (spray.size() < spray_opts.max_particles) {
        const auto hash = static_cast<std::uint32_t>(i * 2654435761u + frame);
        const float frac =
            static_cast<float>(hash) /
            static_cast<float>(std::numeric_limits<std::uint32_t>::max());
        const float r = frac < 0.7f
                            ? std::lerp(35.0e-6f, 85.0e-6f, frac / 0.7f)
                            : std::lerp(0.4e-3f, 1.2e-3f, (frac - 0.7f) / 0.3f);
        spray.append({wp.x[i], wp.y[i], wp.z[i]},
                     {wp.vx[i], wp.vy[i], wp.vz[i]}, r,
                     std::lerp(spray_opts.min_lifetime_s,
                               spray_opts.max_lifetime_s, frac));
      }
      // Seed Eulerian mist near plunge-pool impact zone (y < 0.55 m).
      if (wp.y[i] < 0.55f) {
        mist.add_density({wp.x[i], wp.y[i] + h, wp.z[i]}, 0.18f);
      }
    }
    // Also deposit mist from fine airborne spray droplets.
    for (std::size_t i = 0; i < spray.size(); i += 4) {
      if (spray.radius[i] < 100.0e-6f) {
        mist.add_density({spray.x[i], spray.y[i], spray.z[i]}, 0.08f);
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

    // Write per-frame PLY caches on last frame (or every 10th frame).
    if (frame == frames || frame % 10 == 0) {
      sim::write_particles_ply(out_dir / frame_filename("water", frame),
                               water.particles);
      sim::Particles spray_pts;
      spray_pts.resize(spray.size());
      for (std::size_t i = 0; i < spray.size(); ++i) {
        spray_pts.x[i] = spray.x[i];
        spray_pts.y[i] = spray.y[i];
        spray_pts.z[i] = spray.z[i];
        spray_pts.vx[i] = spray.vx[i];
        spray_pts.vy[i] = spray.vy[i];
        spray_pts.vz[i] = spray.vz[i];
      }
      sim::write_particles_ply(out_dir / frame_filename("spray", frame),
                               spray_pts);
      mist.write_mist_ply(out_dir / frame_filename("mist", frame), 0.02f);
    }

    if (frame == 1 || frame % 20 == 0 || frame == frames) {
      std::cout << "Frame " << frame << "/" << frames << " (t=" << std::fixed
                << std::setprecision(2) << sim_time
                << "s) | water=" << water.particles.size()
                << " | spray=" << spray.size()
                << " | mist_mass=" << std::setprecision(3) << mist.total_mass()
                << " | air_Ma=" << air_mach << "\n";
    }
  }
  return 0;
}
