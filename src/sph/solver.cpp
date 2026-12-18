#include "sph/solver.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace sph {
namespace {

constexpr float kTaitGamma = 7.0f;
constexpr float kSmoothingRatio = 2.0f;
constexpr float kViscosityEpsilonSq = 0.01f;
constexpr float kMinDistanceEpsilon = 1.0e-6f;

// 3D cubic-spline kernel W(r, h) with compact support r in [0, h].
inline float cubic_spline_w(float r, float h) {
  const float q = r / h;
  if (q >= 1.0f) return 0.0f;
  const float sigma = 8.0f / (std::numbers::pi_v<float> * h * h * h);
  if (q <= 0.5f) {
    return sigma * (1.0f - 6.0f * q * q + 6.0f * q * q * q);
  }
  const float t = 1.0f - q;
  return sigma * 2.0f * t * t * t;
}

// Scalar derivative dW/dr for 3D cubic-spline kernel (<= 0 for r in (0, h)).
inline float cubic_spline_dw_dr(float r, float h) {
  const float q = r / h;
  if (q <= 0.0f || q >= 1.0f) return 0.0f;
  const float sigma = 8.0f / (std::numbers::pi_v<float> * h * h * h);
  if (q <= 0.5f) {
    return (sigma / h) * (-12.0f * q + 18.0f * q * q);
  }
  const float t = 1.0f - q;
  return (sigma / h) * (-6.0f * t * t);
}

// Akinci (2013) cohesion spline C(r, h): repulsive at very short range (r <
// h/2) and attractive at medium range (h/2 < r < h) to form coherent droplets.
inline float cohesion_kernel(float r, float h) {
  if (r <= 0.0f || r >= h) return 0.0f;
  const float h3 = h * h * h;
  const float h6 = h3 * h3;
  const float h9 = h6 * h3;
  const float coeff = 32.0f / (std::numbers::pi_v<float> * h9);
  const float hmr = h - r;
  const float term = hmr * hmr * hmr * r * r * r;
  if (2.0f * r > h) {
    return coeff * term;
  }
  return coeff * (2.0f * term - h6 / 64.0f);
}

// Spread lower 21 bits of v so each bit is separated by two 0-bits for 3D
// Morton (Z-order) curve encoding.
inline std::uint64_t split_by_3(std::uint32_t v) {
  std::uint64_t x = v & 0x1fffffu;
  x = (x | (x << 32)) & 0x1f00000000ffffULL;
  x = (x | (x << 16)) & 0x1f0000ff0000ffULL;
  x = (x | (x << 8)) & 0x100f00f00f00f00fULL;
  x = (x | (x << 4)) & 0x10c30c30c30c30c3ULL;
  x = (x | (x << 2)) & 0x1249249249249249ULL;
  return x;
}

inline std::uint64_t morton_cell(int ix, int iy, int iz) {
  constexpr std::int64_t kBias = 1 << 20;
  const auto ux =
      static_cast<std::uint32_t>(static_cast<std::int64_t>(ix) + kBias);
  const auto uy =
      static_cast<std::uint32_t>(static_cast<std::int64_t>(iy) + kBias);
  const auto uz =
      static_cast<std::uint32_t>(static_cast<std::int64_t>(iz) + kBias);
  return split_by_3(ux) | (split_by_3(uy) << 1) | (split_by_3(uz) << 2);
}

struct CellRange {
  std::uint64_t key = 0;
  std::size_t begin = 0;
  std::size_t end = 0;
};

inline int safe_cell_coord(float p, float inv_h) {
  if (!std::isfinite(p)) return 0;
  constexpr double kMaxCell = static_cast<double>((1 << 20) - 2);
  const double raw = std::floor(static_cast<double>(p) * inv_h);
  return static_cast<int>(std::clamp(raw, -kMaxCell, kMaxCell));
}
inline const CellRange *find_cell(const std::vector<CellRange> &cells,
                                  std::uint64_t key) {
  const auto it = std::lower_bound(
      cells.begin(), cells.end(), key,
      [](const CellRange &c, std::uint64_t k) { return c.key < k; });
  if (it == cells.end() || it->key != key) return nullptr;
  return &(*it);
}

}  // namespace

SphSolver::SphSolver(SphOptions options) : options_(options) {
  validate_options();
  smoothing_radius_ = kSmoothingRatio * options_.particle_spacing_m;
  const float dx = options_.particle_spacing_m;
  particle_mass_ = options_.rest_density_kg_m3 * dx * dx * dx;
}

void SphSolver::validate_options() const {
  if (!std::isfinite(options_.particle_spacing_m) ||
      !(options_.particle_spacing_m > 0.0f))
    throw std::invalid_argument("SphOptions::particle_spacing_m must be > 0");
  if (!std::isfinite(options_.rest_density_kg_m3) ||
      !(options_.rest_density_kg_m3 > 0.0f))
    throw std::invalid_argument("SphOptions::rest_density_kg_m3 must be > 0");
  if (!std::isfinite(options_.sound_speed_ms) ||
      !(options_.sound_speed_ms > 0.0f))
    throw std::invalid_argument("SphOptions::sound_speed_ms must be > 0");
  if (!std::isfinite(options_.viscosity_alpha) ||
      options_.viscosity_alpha < 0.0f)
    throw std::invalid_argument("SphOptions::viscosity_alpha must be >= 0");
  if (!std::isfinite(options_.cohesion_strength) ||
      options_.cohesion_strength < 0.0f)
    throw std::invalid_argument("SphOptions::cohesion_strength must be >= 0");
  if (!std::isfinite(options_.wall_restitution) ||
      options_.wall_restitution < 0.0f || options_.wall_restitution > 1.0f)
    throw std::invalid_argument(
        "SphOptions::wall_restitution must be in [0, 1]");
  for (int a = 0; a < 3; ++a) {
    if (!std::isfinite(options_.gravity_ms2[a]) ||
        !std::isfinite(options_.box_min[a]) ||
        !std::isfinite(options_.box_max[a]) ||
        !(options_.box_min[a] < options_.box_max[a])) {
      throw std::invalid_argument("SphOptions bounds/gravity invalid");
    }
  }
}

void SphSolver::seed_block(std::array<float, 3> origin,
                           std::array<float, 3> size,
                           std::array<float, 3> velocity) {
  for (int a = 0; a < 3; ++a) {
    if (!std::isfinite(origin[a]) || !std::isfinite(size[a]) ||
        !(size[a] > 0.0f) || !std::isfinite(velocity[a])) {
      throw std::invalid_argument("SphSolver::seed_block inputs invalid");
    }
  }
  const float dx = options_.particle_spacing_m;
  const int nx = std::max(1, static_cast<int>(std::floor(size[0] / dx)));
  const int ny = std::max(1, static_cast<int>(std::floor(size[1] / dx)));
  const int nz = std::max(1, static_cast<int>(std::floor(size[2] / dx)));
  const std::size_t old_n = particles.size();
  const std::size_t add_n = static_cast<std::size_t>(nx) *
                            static_cast<std::size_t>(ny) *
                            static_cast<std::size_t>(nz);
  particles.resize(old_n + add_n);
  std::size_t idx = old_n;
  for (int k = 0; k < nz; ++k) {
    for (int j = 0; j < ny; ++j) {
      for (int i = 0; i < nx; ++i) {
        particles.x[idx] = origin[0] + (static_cast<float>(i) + 0.5f) * dx;
        particles.y[idx] = origin[1] + (static_cast<float>(j) + 0.5f) * dx;
        particles.z[idx] = origin[2] + (static_cast<float>(k) + 0.5f) * dx;
        particles.vx[idx] = velocity[0];
        particles.vy[idx] = velocity[1];
        particles.vz[idx] = velocity[2];
        ++idx;
      }
    }
  }
  density_.resize(particles.size(), options_.rest_density_kg_m3);
  pressure_.resize(particles.size(), 0.0f);
  neighbor_counts_.resize(particles.size(), 0);
}

void SphSolver::step(float dt) {
  if (!std::isfinite(dt) || !(dt > 0.0f))
    throw std::invalid_argument("SphSolver::step requires positive finite dt");
  particles.validate();
  const std::size_t n = particles.size();
  if (n == 0) return;

  const float h = smoothing_radius_;
  const float inv_h = 1.0f / h;
  const float h2 = h * h;
  const float m = particle_mass_;
  const float rho0 = options_.rest_density_kg_m3;
  const float cs = options_.sound_speed_ms;
  const float eos_b = rho0 * cs * cs / kTaitGamma;

  // 1. Morton (Z-order) sort particles into spatially coherent contiguous
  //    memory and build a flat sorted cell-range table (zero per-cell heap
  //    allocations, L1/L2 cache-friendly 27-cell neighborhood traversal).
  auto cell_coord = [&](float p) { return safe_cell_coord(p, inv_h); };
  std::vector<std::pair<std::uint64_t, std::size_t>> keys(n);
  for (std::size_t i = 0; i < n; ++i) {
    keys[i] = {
        morton_cell(cell_coord(particles.x[i]), cell_coord(particles.y[i]),
                    cell_coord(particles.z[i])),
        i};
  }
  std::sort(keys.begin(), keys.end(),
            [](const auto &a, const auto &b) { return a.first < b.first; });

  // Reorder SoA particle arrays into Morton order.
  sim::Particles sorted;
  sorted.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t src = keys[i].second;
    sorted.x[i] = particles.x[src];
    sorted.y[i] = particles.y[src];
    sorted.z[i] = particles.z[src];
    sorted.vx[i] = particles.vx[src];
    sorted.vy[i] = particles.vy[src];
    sorted.vz[i] = particles.vz[src];
  }
  particles = std::move(sorted);

  std::vector<CellRange> cells;
  cells.reserve(n);
  for (std::size_t i = 0; i < n;) {
    const std::uint64_t k = keys[i].first;
    std::size_t j = i + 1;
    while (j < n && keys[j].first == k) ++j;
    cells.push_back(CellRange{k, i, j});
    i = j;
  }

  density_.assign(n, 0.0f);
  pressure_.assign(n, 0.0f);
  neighbor_counts_.assign(n, 0);

  // 2. Compute density, neighbor counts, and Tait EOS pressure.
  constexpr std::size_t kParallelSphThreshold = 4096;
  const float w_self = cubic_spline_w(0.0f, h);
#pragma omp parallel for if (n >= kParallelSphThreshold)
  for (std::size_t i = 0; i < n; ++i) {
    const float xi = particles.x[i], yi = particles.y[i], zi = particles.z[i];
    const int cx = cell_coord(xi), cy = cell_coord(yi), cz = cell_coord(zi);
    float rho = m * w_self;
    int nbrs = 0;
    for (int dz = -1; dz <= 1; ++dz) {
      for (int dy = -1; dy <= 1; ++dy) {
        for (int dx = -1; dx <= 1; ++dx) {
          const CellRange *range =
              find_cell(cells, morton_cell(cx + dx, cy + dy, cz + dz));
          if (!range) continue;
          for (std::size_t j = range->begin; j < range->end; ++j) {
            if (j == i) continue;
            const float rx = xi - particles.x[j];
            const float ry = yi - particles.y[j];
            const float rz = zi - particles.z[j];
            const float r2 = rx * rx + ry * ry + rz * rz;
            if (r2 < h2) {
              rho += m * cubic_spline_w(std::sqrt(r2), h);
              ++nbrs;
            }
          }
        }
      }
    }
    density_[i] = std::max(rho, rho0 * 0.1f);
    neighbor_counts_[i] = nbrs;
    const float ratio = density_[i] / rho0;
    pressure_[i] =
        ratio > 1.0f ? eos_b * (std::pow(ratio, kTaitGamma) - 1.0f) : 0.0f;
  }

  // 3. Accumulate pressure, artificial viscosity, cohesion, and gravity forces.
  std::vector<float> ax(n, options_.gravity_ms2[0]);
  std::vector<float> ay(n, options_.gravity_ms2[1]);
  std::vector<float> az(n, options_.gravity_ms2[2]);

#pragma omp parallel for if (n >= kParallelSphThreshold)
  for (std::size_t i = 0; i < n; ++i) {
    const float xi = particles.x[i], yi = particles.y[i], zi = particles.z[i];
    const float vxi = particles.vx[i], vyi = particles.vy[i],
                vzi = particles.vz[i];
    const float rho_i = density_[i];
    const float p_over_rho2_i = pressure_[i] / (rho_i * rho_i);
    const int cx = cell_coord(xi), cy = cell_coord(yi), cz = cell_coord(zi);

    for (int dz = -1; dz <= 1; ++dz) {
      for (int dy = -1; dy <= 1; ++dy) {
        for (int dx = -1; dx <= 1; ++dx) {
          const CellRange *range =
              find_cell(cells, morton_cell(cx + dx, cy + dy, cz + dz));
          if (!range) continue;
          for (std::size_t j = range->begin; j < range->end; ++j) {
            if (j == i) continue;
            const float rx = xi - particles.x[j];
            const float ry = yi - particles.y[j];
            const float rz = zi - particles.z[j];
            const float r2 = rx * rx + ry * ry + rz * rz;
            if (r2 >= h2 || r2 < kMinDistanceEpsilon * kMinDistanceEpsilon)
              continue;
            const float r = std::sqrt(r2);
            const float inv_r = 1.0f / r;
            const float dw_dr = cubic_spline_dw_dr(r, h);

            // Symmetric pressure gradient.
            const float rho_j = density_[j];
            float mag =
                -m * (p_over_rho2_i + pressure_[j] / (rho_j * rho_j)) * dw_dr;

            // Monaghan artificial viscosity (approaching pairs only).
            const float vr = (vxi - particles.vx[j]) * rx +
                             (vyi - particles.vy[j]) * ry +
                             (vzi - particles.vz[j]) * rz;
            if (vr < 0.0f && options_.viscosity_alpha > 0.0f) {
              const float rho_bar = 0.5f * (rho_i + rho_j);
              const float pi_ij = (-options_.viscosity_alpha * cs * h * vr) /
                                  (rho_bar * (r2 + kViscosityEpsilonSq * h2));
              mag += -m * pi_ij * dw_dr;
            }

            // Akinci cohesion / surface tension.
            if (options_.cohesion_strength > 0.0f) {
              mag += -options_.cohesion_strength * m * cohesion_kernel(r, h);
            }

            ax[i] += mag * rx * inv_r;
            ay[i] += mag * ry * inv_r;
            az[i] += mag * rz * inv_r;
          }
        }
      }
    }
  }

  // 4. Symplectic Euler integration and box boundary collisions.
  const float rest = options_.wall_restitution;
  for (std::size_t i = 0; i < n; ++i) {
    particles.vx[i] += ax[i] * dt;
    particles.vy[i] += ay[i] * dt;
    particles.vz[i] += az[i] * dt;
    particles.x[i] += particles.vx[i] * dt;
    particles.y[i] += particles.vy[i] * dt;
    particles.z[i] += particles.vz[i] * dt;

    auto collide_axis = [&](float &pos, float &vel, float lo, float hi) {
      if (pos < lo) {
        pos = lo;
        if (vel < 0.0f) vel = -vel * rest;
      } else if (pos > hi) {
        pos = hi;
        if (vel > 0.0f) vel = -vel * rest;
      }
    };
    collide_axis(particles.x[i], particles.vx[i], options_.box_min[0],
                 options_.box_max[0]);
    collide_axis(particles.y[i], particles.vy[i], options_.box_min[1],
                 options_.box_max[1]);
    collide_axis(particles.z[i], particles.vz[i], options_.box_min[2],
                 options_.box_max[2]);
  }
}

float SphSolver::cfl_dt(float cfl_target) const {
  if (!std::isfinite(cfl_target) || !(cfl_target > 0.0f))
    throw std::invalid_argument("SphSolver::cfl_dt requires positive target");
  float max_v2 = 0.0f;
  float max_rho_ratio = 1.0f;
  for (std::size_t i = 0; i < particles.size(); ++i) {
    const float v2 = particles.vx[i] * particles.vx[i] +
                     particles.vy[i] * particles.vy[i] +
                     particles.vz[i] * particles.vz[i];
    max_v2 = std::max(max_v2, v2);
    if (i < density_.size()) {
      max_rho_ratio =
          std::max(max_rho_ratio, density_[i] / options_.rest_density_kg_m3);
    }
  }
  // Effective Tait sound speed under compression c_eff = c_s * (rho/rho0)^3
  // plus Monaghan artificial viscosity stability factor (1 + 0.6 * alpha).
  const float c_eff = options_.sound_speed_ms *
                      std::pow(max_rho_ratio, 0.5f * (kTaitGamma - 1.0f));
  const float visc_scale = 1.0f + 0.6f * options_.viscosity_alpha;
  return cfl_target * smoothing_radius_ /
         (c_eff * visc_scale + std::sqrt(max_v2));
}

sim::Particles SphSolver::extract_isolated(int max_neighbors,
                                           float min_speed_ms) {
  sim::Particles extracted;
  sim::Particles kept;
  std::vector<float> kept_density;
  std::vector<float> kept_pressure;
  std::vector<int> kept_neighbors;

  const std::size_t n = particles.size();
  if (n == 0) return extracted;

  // Recompute neighbor counts on current positions so newly seeded or recently
  // moved clusters are never misclassified as isolated.
  const float h = smoothing_radius_;
  const float inv_h = 1.0f / h;
  const float h2 = h * h;
  std::vector<std::pair<std::uint64_t, std::size_t>> keys(n);
  for (std::size_t i = 0; i < n; ++i) {
    keys[i] = {morton_cell(safe_cell_coord(particles.x[i], inv_h),
                           safe_cell_coord(particles.y[i], inv_h),
                           safe_cell_coord(particles.z[i], inv_h)),
               i};
  }
  std::sort(keys.begin(), keys.end(),
            [](const auto &a, const auto &b) { return a.first < b.first; });
  std::vector<CellRange> cells;
  cells.reserve(n);
  for (std::size_t i = 0; i < n;) {
    const std::uint64_t k = keys[i].first;
    std::size_t j = i + 1;
    while (j < n && keys[j].first == k) ++j;
    cells.push_back(CellRange{k, i, j});
    i = j;
  }
  neighbor_counts_.assign(n, 0);
  for (std::size_t i = 0; i < n; ++i) {
    const float xi = particles.x[i], yi = particles.y[i], zi = particles.z[i];
    const int cx = safe_cell_coord(xi, inv_h);
    const int cy = safe_cell_coord(yi, inv_h);
    const int cz = safe_cell_coord(zi, inv_h);
    int nbrs = 0;
    for (int dz = -1; dz <= 1; ++dz) {
      for (int dy = -1; dy <= 1; ++dy) {
        for (int dx = -1; dx <= 1; ++dx) {
          const CellRange *range =
              find_cell(cells, morton_cell(cx + dx, cy + dy, cz + dz));
          if (!range) continue;
          for (std::size_t slot = range->begin; slot < range->end; ++slot) {
            const std::size_t j = keys[slot].second;
            if (j == i) continue;
            const float rx = xi - particles.x[j];
            const float ry = yi - particles.y[j];
            const float rz = zi - particles.z[j];
            if (rx * rx + ry * ry + rz * rz < h2) ++nbrs;
          }
        }
      }
    }
    neighbor_counts_[i] = nbrs;
  }

  const float min_v2 = min_speed_ms * min_speed_ms;
  auto push = [](sim::Particles &dst, const sim::Particles &src,
                 std::size_t i) {
    dst.x.push_back(src.x[i]);
    dst.y.push_back(src.y[i]);
    dst.z.push_back(src.z[i]);
    dst.vx.push_back(src.vx[i]);
    dst.vy.push_back(src.vy[i]);
    dst.vz.push_back(src.vz[i]);
    dst.c_ux.push_back(0.0f);
    dst.c_uy.push_back(0.0f);
    dst.c_uz.push_back(0.0f);
    dst.c_vx.push_back(0.0f);
    dst.c_vy.push_back(0.0f);
    dst.c_vz.push_back(0.0f);
    dst.c_wx.push_back(0.0f);
    dst.c_wy.push_back(0.0f);
    dst.c_wz.push_back(0.0f);
  };

  for (std::size_t i = 0; i < n; ++i) {
    const int nbrs = i < neighbor_counts_.size() ? neighbor_counts_[i] : 0;
    const float v2 = particles.vx[i] * particles.vx[i] +
                     particles.vy[i] * particles.vy[i] +
                     particles.vz[i] * particles.vz[i];
    if (nbrs <= max_neighbors && v2 >= min_v2) {
      push(extracted, particles, i);
    } else {
      push(kept, particles, i);
      kept_density.push_back(i < density_.size() ? density_[i]
                                                 : options_.rest_density_kg_m3);
      kept_pressure.push_back(i < pressure_.size() ? pressure_[i] : 0.0f);
      kept_neighbors.push_back(nbrs);
    }
  }
  particles = std::move(kept);
  density_ = std::move(kept_density);
  pressure_ = std::move(kept_pressure);
  neighbor_counts_ = std::move(kept_neighbors);
  return extracted;
}

SphDiagnostics SphSolver::diagnostics() const {
  SphDiagnostics d;
  d.particle_count = particles.size();
  const double m = static_cast<double>(particle_mass_);
  for (std::size_t i = 0; i < particles.size(); ++i) {
    const double vx = particles.vx[i], vy = particles.vy[i],
                 vz = particles.vz[i];
    const double v2 = vx * vx + vy * vy + vz * vz;
    d.max_speed_ms = std::max(d.max_speed_ms, std::sqrt(v2));
    d.kinetic_energy_j += 0.5 * m * v2;
    d.potential_energy_j += -m * (static_cast<double>(options_.gravity_ms2[0]) *
                                      (particles.x[i] - options_.box_min[0]) +
                                  static_cast<double>(options_.gravity_ms2[1]) *
                                      (particles.y[i] - options_.box_min[1]) +
                                  static_cast<double>(options_.gravity_ms2[2]) *
                                      (particles.z[i] - options_.box_min[2]));
    if (i < density_.size()) {
      d.max_density_ratio = std::max(
          d.max_density_ratio,
          static_cast<double>(density_[i] / options_.rest_density_kg_m3));
    }
    if (i < neighbor_counts_.size() && neighbor_counts_[i] <= 2) {
      ++d.isolated_particles;
    }
  }
  return d;
}

}  // namespace sph
