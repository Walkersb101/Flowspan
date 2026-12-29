#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace spray {

// Structure-of-arrays container for Lagrangian whitewater foam & rising bubble
// particles (Ihmsen et al. 2012 "Unified Spray, Foam and Air Bubbles").
struct WhitewaterFoam {
  std::vector<float> x, y, z;
  std::vector<float> vx, vy, vz;
  std::vector<float> radius;  // bubble/foam cluster radius (m)
  std::vector<float> age;
  std::vector<float> lifetime;

  std::size_t size() const { return x.size(); }
  bool empty() const { return x.empty(); }

  void clear() {
    x.clear();
    y.clear();
    z.clear();
    vx.clear();
    vy.clear();
    vz.clear();
    radius.clear();
    age.clear();
    lifetime.clear();
  }

  void reserve(std::size_t n) {
    x.reserve(n);
    y.reserve(n);
    z.reserve(n);
    vx.reserve(n);
    vy.reserve(n);
    vz.reserve(n);
    radius.reserve(n);
    age.reserve(n);
    lifetime.reserve(n);
  }

  void append(std::array<float, 3> pos, std::array<float, 3> vel, float r_m,
              float max_life_s) {
    x.push_back(pos[0]);
    y.push_back(pos[1]);
    z.push_back(pos[2]);
    vx.push_back(vel[0]);
    vy.push_back(vel[1]);
    vz.push_back(vel[2]);
    radius.push_back(r_m);
    age.push_back(0.0f);
    lifetime.push_back(max_life_s);
  }

  void erase_swap(std::size_t idx) {
    const std::size_t last = size() - 1;
    if (idx != last) {
      x[idx] = x[last];
      y[idx] = y[last];
      z[idx] = z[last];
      vx[idx] = vx[last];
      vy[idx] = vy[last];
      vz[idx] = vz[last];
      radius[idx] = radius[last];
      age[idx] = age[last];
      lifetime[idx] = lifetime[last];
    }
    x.pop_back();
    y.pop_back();
    z.pop_back();
    vx.pop_back();
    vy.pop_back();
    vz.pop_back();
    radius.pop_back();
    age.pop_back();
    lifetime.pop_back();
  }
};

struct WhitewaterOptions {
  std::size_t max_particles = 60000;
  float min_radius_m = 0.0012f;
  float max_radius_m = 0.0032f;
  float min_lifetime_s = 0.55f;
  float max_lifetime_s = 1.85f;
  float buoyancy_ms = 0.35f;  // upward bubble rise speed when submerged
  float velocity_relax_rate =
      14.0f;  // s^-1 tracking of carrier liquid velocity
  float gravity_ms2 = 9.81f;
};

// Advances whitewater foam/bubble particles:
// - When inside or on the liquid (`sample_liquid_vel(pos, vel)` returns true),
//   foam relaxes tightly toward the liquid velocity with gentle upward buoyancy
//   so it rides along falling waterfall crests and churns across the pool.
// - When briefly airborne, foam follows ballistic gravity until re-entering
//   water or expiring.
template <typename LiquidSampler>
inline void advect_whitewater(WhitewaterFoam &foam, float dt,
                              const WhitewaterOptions &opts,
                              LiquidSampler &&sample_liquid_vel,
                              std::array<float, 3> box_min,
                              std::array<float, 3> box_max) {
  if (!(dt > 0.0f) || !std::isfinite(dt)) return;
  const float alpha =
      (opts.velocity_relax_rate * dt) / (1.0f + opts.velocity_relax_rate * dt);

  std::size_t i = 0;
  while (i < foam.size()) {
    foam.age[i] += dt;
    if (foam.age[i] >= foam.lifetime[i]) {
      foam.erase_swap(i);
      continue;
    }

    std::array<float, 3> u_liq{};
    const bool in_liquid =
        sample_liquid_vel({foam.x[i], foam.y[i], foam.z[i]}, u_liq);
    if (in_liquid) {
      foam.vx[i] += alpha * (u_liq[0] - foam.vx[i]);
      foam.vy[i] += alpha * ((u_liq[1] + opts.buoyancy_ms) - foam.vy[i]);
      foam.vz[i] += alpha * (u_liq[2] - foam.vz[i]);
    } else {
      foam.vy[i] -= opts.gravity_ms2 * dt;
    }

    foam.x[i] += foam.vx[i] * dt;
    foam.y[i] += foam.vy[i] * dt;
    foam.z[i] += foam.vz[i] * dt;

    if (foam.x[i] < box_min[0] || foam.x[i] > box_max[0] ||
        foam.y[i] < box_min[1] || foam.y[i] > box_max[1] ||
        foam.z[i] < box_min[2] || foam.z[i] > box_max[2]) {
      foam.erase_swap(i);
      continue;
    }
    ++i;
  }
}

// Writes whitewater foam particles to a compact binary little-endian PLY with
// per-particle physical radius (m) for Blender Geometry Nodes instancing.
inline void write_whitewater_ply_binary(const std::filesystem::path &path,
                                        const WhitewaterFoam &foam) {
  if (path.has_parent_path())
    std::filesystem::create_directories(path.parent_path());
  std::ofstream out(path, std::ios::binary | std::ios::trunc);
  if (!out)
    throw std::runtime_error("Failed to open whitewater PLY output: " +
                             path.string());

  out << "ply\n"
      << "format binary_little_endian 1.0\n"
      << "comment Flowspan whitewater foam cache\n"
      << "element vertex " << foam.size() << "\n"
      << "property float x\n"
      << "property float y\n"
      << "property float z\n"
      << "property float radius\n"
      << "end_header\n";

  constexpr std::size_t kChunk = 32768;
  std::vector<float> buf;
  buf.reserve(kChunk * 4);
  for (std::size_t base = 0; base < foam.size(); base += kChunk) {
    const std::size_t count = std::min(kChunk, foam.size() - base);
    buf.resize(count * 4);
    for (std::size_t k = 0; k < count; ++k) {
      const float life_frac =
          1.0f - std::clamp(foam.age[base + k] /
                                std::max(1.0e-5f, foam.lifetime[base + k]),
                            0.0f, 1.0f);
      // Taper foam bubble radius smoothly as it dissolves near end of life.
      const float r_vis = foam.radius[base + k] * std::sqrt(life_frac);
      buf[4 * k + 0] = foam.x[base + k];
      buf[4 * k + 1] = foam.y[base + k];
      buf[4 * k + 2] = foam.z[base + k];
      buf[4 * k + 3] = r_vis;
    }
    out.write(reinterpret_cast<const char *>(buf.data()),
              static_cast<std::streamsize>(buf.size() * sizeof(float)));
  }
  if (!out.good())
    throw std::runtime_error("Failed while writing whitewater PLY output: " +
                             path.string());
}

}  // namespace spray
