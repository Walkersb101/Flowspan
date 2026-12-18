#pragma once

#include <array>
#include <cmath>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "sim/lattice.hpp"
#include "sim/source_sink.hpp"
#include "sim/transform.hpp"

namespace sim {

inline constexpr int kSceneConfigSchemaVersion = 1;

struct NestedAirRegionConfig {
  std::array<float, 3> world_min{0.0f, 0.0f, 0.0f};
  std::array<float, 3> world_max{0.0f, 0.0f, 0.0f};
  int refinement_factor = 2;
  int buffer_cells = 2;
};

struct FluidDomainConfig {
  std::string name = "fluid_0";
  Lattice3D lattice{32, 32, 32, 1.0f / 32.0f};
  RigidTransform3D transform = RigidTransform3D::identity();
  int substeps_per_window = 1;
  bool use_apic = true;
  float flip_ratio = 0.95f;
  float vorticity_confinement = 0.0f;
};

struct AirDomainConfig {
  std::string name = "air_0";
  Lattice3D lattice{24, 24, 16, 1.0f / 24.0f};
  double kinematic_viscosity_m2_s = 0.01;
  double smagorinsky_cs = 0.15;
  int lbm_substeps = 4;
  std::array<double, 3> wind_accel_ms2{1.8, 0.0, 0.0};
  std::vector<NestedAirRegionConfig> nested_regions;
};

struct CouplingConfig {
  float drag_coefficient = 2.2f;
  float funnel_left_height_m = 0.0f;
};

// Versioned, solver-agnostic scene description shared by headless runners,
// the interactive viewer, and future DCC/Blender exporters.
struct SceneConfig {
  int schema_version = kSceneConfigSchemaVersion;
  std::string name = "default";
  std::array<float, 3> gravity_ms2{0.0f, -9.81f, 0.0f};
  float frame_dt_s = 0.006f;
  int total_frames = 240;

  std::vector<FluidDomainConfig> fluid_domains;
  std::vector<AirDomainConfig> air_domains;
  std::vector<ParticleSource> sources;
  std::vector<ParticleSink> sinks;
  CouplingConfig coupling;

  void validate() const {
    if (schema_version != kSceneConfigSchemaVersion)
      throw std::invalid_argument("Unsupported SceneConfig schema_version");
    if (name.empty())
      throw std::invalid_argument("SceneConfig name must not be empty");
    for (float g : gravity_ms2) {
      if (!std::isfinite(g))
        throw std::invalid_argument("SceneConfig gravity must be finite");
    }
    if (!std::isfinite(frame_dt_s) || !(frame_dt_s > 0.0f))
      throw std::invalid_argument("SceneConfig frame_dt_s must be positive");
    if (total_frames < 1)
      throw std::invalid_argument("SceneConfig total_frames must be >= 1");
    for (const auto &f : fluid_domains) {
      if (f.substeps_per_window < 1)
        throw std::invalid_argument("FluidDomainConfig substeps must be >= 1");
      if (!std::isfinite(f.flip_ratio) || f.flip_ratio < 0.0f ||
          f.flip_ratio > 1.0f)
        throw std::invalid_argument(
            "FluidDomainConfig flip_ratio out of [0,1]");
      if (!std::isfinite(f.vorticity_confinement) ||
          f.vorticity_confinement < 0.0f)
        throw std::invalid_argument(
            "FluidDomainConfig vorticity_confinement must be >= 0");
    }
    for (const auto &a : air_domains) {
      if (a.lbm_substeps < 1)
        throw std::invalid_argument(
            "AirDomainConfig lbm_substeps must be >= 1");
      if (!std::isfinite(a.kinematic_viscosity_m2_s) ||
          !(a.kinematic_viscosity_m2_s > 0.0))
        throw std::invalid_argument(
            "AirDomainConfig kinematic_viscosity_m2_s must be positive");
      if (!std::isfinite(a.smagorinsky_cs) || a.smagorinsky_cs < 0.0)
        throw std::invalid_argument(
            "AirDomainConfig smagorinsky_cs must be >= 0");
    }
  }

  // Built-in preset: single-domain dam break.
  static SceneConfig default_dam_break() {
    SceneConfig cfg;
    cfg.name = "dam_break";
    cfg.frame_dt_s = 1.0f / 60.0f;
    cfg.total_frames = 240;
    cfg.fluid_domains.push_back(FluidDomainConfig{
        .name = "tank",
        .lattice = Lattice3D(32, 32, 32, 1.0f / 32.0f),
        .use_apic = false,
        .flip_ratio = 0.95f,
    });
    return cfg;
  }

  // Built-in preset: coupled wind-over-waterfall with 2:1 nested LBM patch and
  // tilted Chimera outlet pipe.
  static SceneConfig wind_waterfall() {
    constexpr float h = 1.0f / 24.0f;
    constexpr float outlet_tilt_rad = -std::numbers::pi_v<float> / 12.0f;
    SceneConfig cfg;
    cfg.name = "wind_waterfall";
    cfg.frame_dt_s = 0.006f;
    cfg.total_frames = 500;

    cfg.fluid_domains.push_back(FluidDomainConfig{
        .name = "main_cube",
        .lattice = Lattice3D(24, 24, 16, h),
        .use_apic = true,
        .vorticity_confinement = 4.0f,
    });

    cfg.fluid_domains.push_back(FluidDomainConfig{
        .name = "outlet_pipe",
        .lattice = Lattice3D(12, 8, 8, h),
        .transform = RigidTransform3D::rotation_z(outlet_tilt_rad,
                                                  {0.95f, 0.02f, 0.1667f}),
        .use_apic = true,
        .vorticity_confinement = 4.0f,
    });

    cfg.air_domains.push_back(AirDomainConfig{
        .name = "air_tunnel",
        .lattice = Lattice3D(24, 24, 16, h),
        .kinematic_viscosity_m2_s = 0.01,
        .smagorinsky_cs = 0.15,
        .lbm_substeps = 4,
        .wind_accel_ms2 = {1.8, 0.0, 0.0},
        .nested_regions = {NestedAirRegionConfig{
            .world_min = {0.25f, 0.08f, 0.08f},
            .world_max = {0.83f, 0.50f, 0.58f},
            .refinement_factor = 2,
            .buffer_cells = 1,
        }},
    });

    cfg.sources.push_back(ParticleSource{
        {0.18f, 0.86f, 0.18f},
        {0.12f, 0.08f, 0.28f},
        {4, 3, 6},
        {0.0f, -0.6f, 0.0f},
        20000,
    });
    cfg.sinks.push_back(
        ParticleSink{{0.35f, 0.0f, 0.0f}, {0.15f, 0.34f, 0.34f}});
    cfg.coupling.drag_coefficient = 2.2f;
    cfg.coupling.funnel_left_height_m = 0.28f;
    return cfg;
  }

  // Minimal dependency-free key=value summary serialization for reproducibility
  // and headless/Blender metadata sidecars.
  std::string to_summary_text() const {
    std::ostringstream os;
    os << "schema_version=" << schema_version << "\n"
       << "name=" << name << "\n"
       << "gravity=" << gravity_ms2[0] << "," << gravity_ms2[1] << ","
       << gravity_ms2[2] << "\n"
       << "frame_dt_s=" << frame_dt_s << "\n"
       << "total_frames=" << total_frames << "\n"
       << "fluid_domains=" << fluid_domains.size() << "\n"
       << "air_domains=" << air_domains.size() << "\n"
       << "sources=" << sources.size() << "\n"
       << "sinks=" << sinks.size() << "\n";
    return os.str();
  }
};

}  // namespace sim
