#include "flip/plic.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>

#include "deposited_mass_projection.hpp"
#include "plic_advection.hpp"
#include "pressure_cg.hpp"

namespace flip {
namespace {

constexpr double kZeroTol = 1e-14;
constexpr double kNormalEps = 1e-12;
constexpr double kFullThreshold = 1.0 - 1e-7;
constexpr double kEmptyThreshold = 1e-7;
constexpr double kNarrowBandCells = 3.0;
constexpr std::array<double, 3> kUnitCenter{0.5, 0.5, 0.5};

// Canonical forward volume V(a) for 0 <= m1 <= m2 <= m3, m1 + m2 + m3 = 1,
// and a in [0, 0.5]. Factors out m1 where a > m1 to avoid 0/0 cancellation.
double canonical_volume_half(double m1, double m2, double m3, double a) {
  if (a <= 0.0) return 0.0;
  if (a >= 0.5) return 0.5;
  // 1D case: m1 == 0, m2 == 0, m3 == 1.
  if (m2 <= kZeroTol) return a / m3;
  // 2D case: m1 == 0, m2 > 0, m3 > 0.
  if (m1 <= kZeroTol) {
    if (a <= m2) return (a * a) / (2.0 * m2 * m3);
    return (2.0 * a - m2) / (2.0 * m3);
  }
  // 3D case: 0 < m1 <= m2 <= m3.
  if (a <= m1) return (a * a * a) / (6.0 * m1 * m2 * m3);
  const double base = (3.0 * a * a - 3.0 * a * m1 + m1 * m1) / (6.0 * m2 * m3);
  if (a <= m2) return base;
  const double m12 = m1 + m2;
  if (a >= m12) return (2.0 * a - m12) / (2.0 * m3);
  const double dm2 = a - m2;
  double v = base - (dm2 * dm2 * dm2) / (6.0 * m1 * m2 * m3);
  if (a > m3) {
    const double dm3 = a - m3;
    v -= (dm3 * dm3 * dm3) / (6.0 * m1 * m2 * m3);
  }
  return std::clamp(v, 0.0, 0.5);
}

// Analytic derivative dV/da for 0 <= m1 <= m2 <= m3, m1 + m2 + m3 = 1,
// a in [0, 0.5].
double canonical_area_half(double m1, double m2, double m3, double a) {
  if (a <= 0.0) return 0.0;
  if (m2 <= kZeroTol) return 1.0 / m3;
  if (m1 <= kZeroTol) {
    if (a <= m2) return a / (m2 * m3);
    return 1.0 / m3;
  }
  if (a <= m1) return (a * a) / (2.0 * m1 * m2 * m3);
  const double base = (2.0 * a - m1) / (2.0 * m2 * m3);
  if (a <= m2) return base;
  const double m12 = m1 + m2;
  if (a >= m12) return 1.0 / m3;
  const double dm2 = a - m2;
  double area = base - (dm2 * dm2) / (2.0 * m1 * m2 * m3);
  if (a > m3) {
    const double dm3 = a - m3;
    area -= (dm3 * dm3) / (2.0 * m1 * m2 * m3);
  }
  return std::max(area, 0.0);
}

// Exact inverse a(V) for 0 <= m1 <= m2 <= m3, m1 + m2 + m3 = 1, V in [0, 0.5].
double canonical_alpha_half(double m1, double m2, double m3, double v) {
  if (v <= 0.0) return 0.0;
  if (v >= 0.5) return 0.5;
  // 1D case.
  if (m2 <= kZeroTol) return v * m3;
  // 2D case.
  if (m1 <= kZeroTol) {
    const double v_m2 = m2 / (2.0 * m3);
    if (v <= v_m2) return std::sqrt(2.0 * m2 * m3 * v);
    return v * m3 + 0.5 * m2;
  }
  // 3D Region 1: a in [0, m1].
  const double v1 = (m1 * m1) / (6.0 * m2 * m3);
  if (v <= v1) return std::cbrt(6.0 * m1 * m2 * m3 * v);

  // 3D Region 2: a in (m1, m2].
  const double v2 = (3.0 * m2 * m2 - 3.0 * m2 * m1 + m1 * m1) / (6.0 * m2 * m3);
  if (v <= v2) {
    const double disc = std::max(0.0, 72.0 * m2 * m3 * v - 3.0 * m1 * m1);
    return 0.5 * m1 + std::sqrt(disc) / 6.0;
  }

  // 3D Region 3b (linear): a in [m1 + m2, 0.5], when m1 + m2 < 0.5.
  const double m12 = m1 + m2;
  if (m12 < 0.5) {
    const double v12 = m12 / (2.0 * m3);
    if (v >= v12) return v * m3 + 0.5 * m12;
  }

  // 3D Regions 3a / 3c: smooth strictly monotone cubic on [m2, min(0.5, m12)].
  double lo = m2;
  double hi = std::min(0.5, m12);
  double a = 0.5 * (lo + hi);
  for (int iter = 0; iter < 32; ++iter) {
    const double f = canonical_volume_half(m1, m2, m3, a) - v;
    if (std::abs(f) <= 1e-15) break;
    if (f < 0.0)
      lo = a;
    else
      hi = a;
    const double df = canonical_area_half(m1, m2, m3, a);
    double next = (df > kZeroTol) ? (a - f / df) : 0.5 * (lo + hi);
    if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);
    if (std::abs(next - a) <= 1e-15) {
      a = next;
      break;
    }
    a = next;
  }
  return a;
}

std::array<double, 3> normalize_or_default(std::array<double, 3> n) {
  const double len = std::hypot(n[0], n[1], n[2]);
  if (!(len > kNormalEps) || !std::isfinite(len)) return {0.0, 1.0, 0.0};
  return {n[0] / len, n[1] / len, n[2] / len};
}

// 3x3x3 Parker-Youngs gradient normal estimation with 90-degree wall ghosts
// (clamped boundary indexing). Outward normal points from liquid (F=1) to air
// (F=0), so n = -grad(F) / |grad(F)|.
std::array<double, 3> estimate_youngs_normal(const Field3D &f, int ic, int jc,
                                             int kc) {
  const auto &cells = f.lattice;
  const auto sample = [&](int i, int j, int k) {
    return double(f(std::clamp(i, 0, cells.nx - 1),
                    std::clamp(j, 0, cells.ny - 1),
                    std::clamp(k, 0, cells.nz - 1)));
  };
  constexpr std::array<double, 3> w{1.0, 2.0, 1.0};
  double gx = 0.0, gy = 0.0, gz = 0.0;
  for (int dk = -1; dk <= 1; ++dk) {
    for (int dj = -1; dj <= 1; ++dj) {
      const double wyz = w[dj + 1] * w[dk + 1];
      gx += wyz * (sample(ic + 1, jc + dj, kc + dk) -
                   sample(ic - 1, jc + dj, kc + dk));
    }
  }
  for (int dk = -1; dk <= 1; ++dk) {
    for (int di = -1; di <= 1; ++di) {
      const double wxz = w[di + 1] * w[dk + 1];
      gy += wxz * (sample(ic + di, jc + 1, kc + dk) -
                   sample(ic + di, jc - 1, kc + dk));
    }
  }
  for (int dj = -1; dj <= 1; ++dj) {
    for (int di = -1; di <= 1; ++di) {
      const double wxy = w[di + 1] * w[dj + 1];
      gz += wxy * (sample(ic + di, jc + dj, kc + 1) -
                   sample(ic + di, jc + dj, kc - 1));
    }
  }
  return normalize_or_default({-gx, -gy, -gz});
}

}  // namespace

double plic_volume_from_alpha(std::array<double, 3> normal, double alpha) {
  const double ax = std::abs(normal[0]);
  const double ay = std::abs(normal[1]);
  const double az = std::abs(normal[2]);
  const double s = ax + ay + az;
  if (!(s > kZeroTol) || !std::isfinite(s) || !std::isfinite(alpha))
    throw std::invalid_argument("PLIC normal must be finite and nonzero");

  double shift = 0.0;
  if (normal[0] < 0.0) shift += ax;
  if (normal[1] < 0.0) shift += ay;
  if (normal[2] < 0.0) shift += az;
  const double a_tilde = (alpha + shift) / s;
  if (a_tilde <= 0.0) return 0.0;
  if (a_tilde >= 1.0) return 1.0;

  std::array<double, 3> m{ax / s, ay / s, az / s};
  std::sort(m.begin(), m.end());
  if (a_tilde <= 0.5) return canonical_volume_half(m[0], m[1], m[2], a_tilde);
  return 1.0 - canonical_volume_half(m[0], m[1], m[2], 1.0 - a_tilde);
}

double plic_alpha_from_volume(std::array<double, 3> normal, double volume) {
  const double len = std::hypot(normal[0], normal[1], normal[2]);
  if (!(len > kZeroTol) || !std::isfinite(len))
    throw std::invalid_argument("PLIC normal must be finite and nonzero");
  if (!std::isfinite(volume))
    throw std::invalid_argument("PLIC volume must be finite");

  const std::array<double, 3> u{normal[0] / len, normal[1] / len,
                                normal[2] / len};
  const double ax = std::abs(u[0]);
  const double ay = std::abs(u[1]);
  const double az = std::abs(u[2]);
  const double s = ax + ay + az;

  double shift = 0.0;
  if (u[0] < 0.0) shift += ax;
  if (u[1] < 0.0) shift += ay;
  if (u[2] < 0.0) shift += az;

  const double v = std::clamp(volume, 0.0, 1.0);
  if (v <= 0.0) return -shift;
  if (v >= 1.0) return s - shift;

  std::array<double, 3> m{ax / s, ay / s, az / s};
  std::sort(m.begin(), m.end());

  const double a_tilde =
      (v <= 0.5) ? canonical_alpha_half(m[0], m[1], m[2], v)
                 : (1.0 - canonical_alpha_half(m[0], m[1], m[2], 1.0 - v));
  return a_tilde * s - shift;
}

double plic_signed_distance(const PlicPlane &plane,
                            std::array<double, 3> point_unit) {
  return plane.normal[0] * point_unit[0] + plane.normal[1] * point_unit[1] +
         plane.normal[2] * point_unit[2] - plane.alpha;
}

double plic_face_theta(const PlicPlane &wet_plane, float wet_fraction,
                       const PlicPlane &air_plane, float air_fraction, int axis,
                       int direction, double theta_min) {
  // Case 1: Mixed wet cell (interface crosses inside wet cell).
  if (wet_plane.valid) {
    const double phi_wet = plic_signed_distance(wet_plane, kUnitCenter);
    const double denom = double(direction) * wet_plane.normal[axis];
    if (phi_wet < 0.0 && denom > kNormalEps)
      return std::clamp(-phi_wet / denom, theta_min, 1.0);
  }
  // Case 2: Full wet cell adjacent to mixed air cell (interface crosses inside
  // air cell, between the shared face and air cell center).
  if (wet_fraction >= float(kFullThreshold) && air_plane.valid) {
    const double phi_air = plic_signed_distance(air_plane, kUnitCenter);
    const double denom = double(direction) * air_plane.normal[axis];
    if (phi_air >= 0.0 && denom > kNormalEps)
      return std::clamp(1.0 - phi_air / denom, theta_min, 1.0);
  }
  // Case 3: Full wet cell bordering an empty air cell -> interface lies on the
  // shared face, halfway between cell centers.
  if (wet_fraction >= float(kFullThreshold) &&
      air_fraction <= float(kEmptyThreshold)) {
    return std::clamp(0.5, theta_min, 1.0);
  }
  return 1.0;
}

void reconstruct_plic(const Field3D &volume_fraction,
                      std::vector<PlicPlane> &planes, Field3D &phi,
                      std::vector<CellType> &cell_types) {
  const auto &cells = volume_fraction.lattice;
  const std::size_t count = cells.size();
  const double h = double(cells.spacing);
  planes.assign(count, PlicPlane{});
  cell_types.assign(count, CellType::air);

  // Dimensionless signed distance in cell units (multiplied by h at the end so
  // intermediate geometry never underflows/overflows for extreme spacings).
  std::vector<double> phi_unit(count, kNarrowBandCells);

  // Pass 1: Reconstruct PLIC planes in mixed cells and seed signed distances.
  for (int k = 0; k < cells.nz; ++k) {
    for (int j = 0; j < cells.ny; ++j) {
      for (int i = 0; i < cells.nx; ++i) {
        const std::size_t idx = cells.index(i, j, k);
        const double f = double(volume_fraction.values[idx]);
        if (f <= kEmptyThreshold) {
          phi_unit[idx] = kNarrowBandCells;
          cell_types[idx] = CellType::air;
        } else if (f >= kFullThreshold) {
          phi_unit[idx] = -kNarrowBandCells;
          cell_types[idx] = CellType::fluid;
        } else {
          const auto n = estimate_youngs_normal(volume_fraction, i, j, k);
          const double alpha = plic_alpha_from_volume(n, f);
          planes[idx] = PlicPlane{n, alpha, true};
          const double d = plic_signed_distance(planes[idx], kUnitCenter);
          phi_unit[idx] = std::clamp(d, -kNarrowBandCells, kNarrowBandCells);
          cell_types[idx] = (d < 0.0) ? CellType::fluid : CellType::air;
        }
      }
    }
  }

  // Pass 2: Populate narrow-band signed distance in full/empty neighbors of
  // interface cells (and across sharp F=1 / F=0 face transitions) so consumers
  // like WindWater air-drag bands and split seam projection see an accurate
  // signed distance in [-3h, +3h].
  constexpr int band = 3;
  for (int k = 0; k < cells.nz; ++k) {
    for (int j = 0; j < cells.ny; ++j) {
      for (int i = 0; i < cells.nx; ++i) {
        const std::size_t idx = cells.index(i, j, k);
        if (planes[idx].valid) {
          const auto &plane = planes[idx];
          const int i_lo = std::max(0, i - band);
          const int i_hi = std::min(cells.nx - 1, i + band);
          const int j_lo = std::max(0, j - band);
          const int j_hi = std::min(cells.ny - 1, j + band);
          const int k_lo = std::max(0, k - band);
          const int k_hi = std::min(cells.nz - 1, k + band);
          for (int nk = k_lo; nk <= k_hi; ++nk) {
            for (int nj = j_lo; nj <= j_hi; ++nj) {
              for (int ni = i_lo; ni <= i_hi; ++ni) {
                const std::size_t nidx = cells.index(ni, nj, nk);
                if (planes[nidx].valid) continue;
                const std::array<double, 3> rel{double(ni - i) + 0.5,
                                                double(nj - j) + 0.5,
                                                double(nk - k) + 0.5};
                const double d = plic_signed_distance(plane, rel);
                if (cell_types[nidx] == CellType::fluid && d < 0.0) {
                  phi_unit[nidx] = std::max(phi_unit[nidx], d);
                } else if (cell_types[nidx] == CellType::air && d >= 0.0) {
                  phi_unit[nidx] = std::min(phi_unit[nidx], d);
                }
              }
            }
          }
        } else if (cell_types[idx] == CellType::fluid) {
          // Sharp F=1 / F=0 boundary: nearest face is 0.5 cells from center.
          const std::array<std::array<int, 3>, 6> dirs{{{-1, 0, 0},
                                                        {1, 0, 0},
                                                        {0, -1, 0},
                                                        {0, 1, 0},
                                                        {0, 0, -1},
                                                        {0, 0, 1}}};
          for (const auto &dir : dirs) {
            const int ni = i + dir[0], nj = j + dir[1], nk = k + dir[2];
            if (ni < 0 || ni >= cells.nx || nj < 0 || nj >= cells.ny ||
                nk < 0 || nk >= cells.nz)
              continue;
            const std::size_t nidx = cells.index(ni, nj, nk);
            if (!planes[nidx].valid && cell_types[nidx] == CellType::air) {
              // Propagate narrow-band distance along the sharp face normal so
              // the 2nd liquid layer sits at -1.5h (inside the drag band).
              for (int step = 0; step < band; ++step) {
                const int fi = i - step * dir[0];
                const int fj = j - step * dir[1];
                const int fk = k - step * dir[2];
                if (fi >= 0 && fi < cells.nx && fj >= 0 && fj < cells.ny &&
                    fk >= 0 && fk < cells.nz) {
                  const std::size_t fidx = cells.index(fi, fj, fk);
                  if (!planes[fidx].valid &&
                      cell_types[fidx] == CellType::fluid)
                    phi_unit[fidx] =
                        std::max(phi_unit[fidx], -(0.5 + double(step)));
                }
                const int ai = ni + step * dir[0];
                const int aj = nj + step * dir[1];
                const int ak = nk + step * dir[2];
                if (ai >= 0 && ai < cells.nx && aj >= 0 && aj < cells.ny &&
                    ak >= 0 && ak < cells.nz) {
                  const std::size_t aidx = cells.index(ai, aj, ak);
                  if (!planes[aidx].valid && cell_types[aidx] == CellType::air)
                    phi_unit[aidx] =
                        std::min(phi_unit[aidx], 0.5 + double(step));
                }
              }
            }
          }
        }
      }
    }
  }

  for (std::size_t idx = 0; idx < count; ++idx) {
    phi.values[idx] = static_cast<float>(
        std::clamp(phi_unit[idx], -kNarrowBandCells, kNarrowBandCells) * h);
  }
}

void initialize_volume_fraction(Field3D &volume_fraction,
                                std::array<float, 3> box_min,
                                std::array<float, 3> box_max) {
  std::ranges::fill(volume_fraction.values, 0.0f);
  add_volume_fraction_block(volume_fraction, box_min, box_max);
}

void add_volume_fraction_block(Field3D &volume_fraction,
                               std::array<float, 3> box_min,
                               std::array<float, 3> box_max) {
  const auto &cells = volume_fraction.lattice;
  const double h = double(cells.spacing);
  for (int k = 0; k < cells.nz; ++k) {
    const double z0 = double(cells.origin[2]) + double(k) * h;
    const double oz = std::max(0.0, std::min(z0 + h, double(box_max[2])) -
                                        std::max(z0, double(box_min[2]))) /
                      h;
    if (oz <= 0.0) continue;
    for (int j = 0; j < cells.ny; ++j) {
      const double y0 = double(cells.origin[1]) + double(j) * h;
      const double oy = std::max(0.0, std::min(y0 + h, double(box_max[1])) -
                                          std::max(y0, double(box_min[1]))) /
                        h;
      if (oy <= 0.0) continue;
      for (int i = 0; i < cells.nx; ++i) {
        const double x0 = double(cells.origin[0]) + double(i) * h;
        const double ox = std::max(0.0, std::min(x0 + h, double(box_max[0])) -
                                            std::max(x0, double(box_min[0]))) /
                          h;
        if (ox <= 0.0) continue;
        float &entry = volume_fraction(i, j, k);
        entry = static_cast<float>(
            std::clamp(double(entry) + ox * oy * oz, 0.0, 1.0));
      }
    }
  }
}

void initialize_volume_fraction(
    Field3D &volume_fraction,
    const std::function<double(double, double)> &surface_y) {
  const auto &cells = volume_fraction.lattice;
  const double h = double(cells.spacing);
  const double bottom = double(cells.origin[1]);
  for (int k = 0; k < cells.nz; ++k) {
    const double z = double(cells.origin[2]) + (double(k) + 0.5) * h;
    for (int i = 0; i < cells.nx; ++i) {
      const double x = double(cells.origin[0]) + (double(i) + 0.5) * h;
      const double eta = surface_y(x, z);
      for (int j = 0; j < cells.ny; ++j) {
        const double y0 = bottom + double(j) * h;
        const double frac = std::clamp((eta - y0) / h, 0.0, 1.0);
        volume_fraction(i, j, k) = static_cast<float>(frac);
      }
    }
  }
}

void sync_volume_fraction_from_particles(Field3D &volume_fraction,
                                         const Particles &particles,
                                         double target_total_cells) {
  const auto &cells = volume_fraction.lattice;
  const std::size_t count = cells.size();
  const int nx = cells.nx, ny = cells.ny, nz = cells.nz;
  std::ranges::fill(volume_fraction.values, 0.0f);
  if (particles.size() == 0) return;

  const double per_particle =
      (target_total_cells > 0.0)
          ? (target_total_cells / double(particles.size()))
          : (1.0 / 8.0);
  std::vector<double> raw(count, 0.0);
  const double h = double(cells.spacing);
  for (std::size_t p = 0; p < particles.size(); ++p) {
    const int i = std::clamp(
        static_cast<int>((double(particles.x[p]) - cells.origin[0]) / h), 0,
        nx - 1);
    const int j = std::clamp(
        static_cast<int>((double(particles.y[p]) - cells.origin[1]) / h), 0,
        ny - 1);
    const int k = std::clamp(
        static_cast<int>((double(particles.z[p]) - cells.origin[2]) / h), 0,
        nz - 1);
    raw[cells.index(i, j, k)] += per_particle;
  }

  // Clamp to [0, 1] and conservatively redistribute any overflow to nearest
  // unsaturated cells via BFS so total liquid volume is preserved.
  const std::array<int, 6> nb_offsets{-1, 1, -nx, nx, -nx * ny, nx * ny};
  std::vector<double> f(count, 0.0);
  std::vector<double> carry(count, 0.0);
  for (std::size_t idx = 0; idx < count; ++idx) {
    f[idx] = std::clamp(raw[idx], 0.0, 1.0);
    carry[idx] = raw[idx] - f[idx];
  }
  for (std::size_t seed = 0; seed < count; ++seed) {
    double rem = carry[seed];
    if (rem <= kZeroTol) continue;
    std::vector<uint8_t> visited(count, 0);
    std::vector<std::size_t> ring{seed};
    visited[seed] = 1;
    while (rem > kZeroTol && !ring.empty()) {
      std::vector<std::size_t> next_ring;
      double capacity = 0.0;
      for (std::size_t c : ring) {
        const int i = int(c % nx);
        const int j = int((c / nx) % ny);
        const int k = int(c / (nx * ny));
        const std::array<bool, 6> valid{i > 0,      i + 1 < nx, j > 0,
                                        j + 1 < ny, k > 0,      k + 1 < nz};
        for (int d = 0; d < 6; ++d) {
          if (!valid[d]) continue;
          const std::size_t nb = c + nb_offsets[d];
          if (visited[nb]) continue;
          visited[nb] = 1;
          next_ring.push_back(nb);
          capacity += (1.0 - f[nb]);
        }
      }
      if (capacity > kZeroTol) {
        const double take = std::min(rem, capacity);
        const double scale = take / capacity;
        for (std::size_t nb : next_ring) {
          const double room = 1.0 - f[nb];
          f[nb] = std::clamp(f[nb] + scale * room, 0.0, 1.0);
        }
        rem -= take;
      }
      ring = std::move(next_ring);
    }
  }
  for (std::size_t idx = 0; idx < count; ++idx)
    volume_fraction.values[idx] = static_cast<float>(f[idx]);
}

void fill_unsupported_active_faces(MacGrid &grid, int layers) {
  if (layers <= 0) return;
  const auto &cells = grid.cells;
  const std::array<int, 3> cell_strides{1, cells.nx, cells.nx * cells.ny};
  const std::array<Field3D *, 3> faces{&grid.velocity.u, &grid.velocity.v,
                                       &grid.velocity.w};
  const std::array<const Field3D *, 3> weights{&grid.weight.u, &grid.weight.v,
                                               &grid.weight.w};
  for (int axis = 0; axis < 3; ++axis) {
    auto &face = *faces[axis];
    const auto &wt = *weights[axis];
    const auto &lat = face.lattice;
    const std::array<int, 3> sizes{lat.nx, lat.ny, lat.nz};
    std::vector<int> valid(face.values.size(), 0);
    for (std::size_t idx = 0; idx < face.values.size(); ++idx) {
      if (wt.values[idx] > 0.0f) valid[idx] = 1;
    }
    for (int step = 1; step <= layers; ++step) {
      for (int k = 0; k < lat.nz; ++k) {
        for (int j = 0; j < lat.ny; ++j) {
          for (int i = 0; i < lat.nx; ++i) {
            const std::array<int, 3> pos{i, j, k};
            if (pos[axis] == 0 || pos[axis] == sizes[axis] - 1) continue;
            const std::size_t idx = lat.index(i, j, k);
            if (valid[idx] != 0) continue;
            const std::size_t c = cells.index(i, j, k);
            if (grid.cell_types[c] != CellType::fluid &&
                grid.cell_types[c - cell_strides[axis]] != CellType::fluid)
              continue;
            double sum = 0.0;
            int n = 0;
            for (int d = 0; d < 3; ++d) {
              for (int off : {-1, 1}) {
                auto nb = pos;
                nb[d] += off;
                if (nb[d] < 0 || nb[d] >= sizes[d]) continue;
                const std::size_t nidx = lat.index(nb[0], nb[1], nb[2]);
                if (valid[nidx] == step) {
                  sum += double(face.values[nidx]);
                  ++n;
                }
              }
            }
            if (n > 0) {
              face.values[idx] = static_cast<float>(sum / double(n));
              valid[idx] = step + 1;
            }
          }
        }
      }
    }
  }
}

void project_with_plic(MacGrid &grid, float dt,
                       std::span<const PlicPlane> planes) {
  if (!(dt > 0.0f && std::isfinite(dt)))
    throw std::invalid_argument("Time step must be finite and positive");
  if (planes.size() != grid.cells.size())
    throw std::invalid_argument("PLIC plane count must match grid cell count");
  grid.enforce_walls();
  if (!project_deposited_mass(grid, dt, 0, grid.cells.nx, 1.0, false, {},
                              PressureDensity::uniform, planes))
    throw std::runtime_error("PLIC pressure projection did not converge");
}

void advect_volume_fraction_plic(Field3D &volume_fraction,
                                 const sim::StaggeredFaces &velocity, float dt,
                                 int step_index, int owned_x_begin,
                                 int owned_x_end, int forced_substeps) {
  if (!(dt > 0.0f && std::isfinite(dt)))
    throw std::invalid_argument("Time step must be finite and positive");
  const auto &cells = volume_fraction.lattice;
  const int nx = cells.nx, ny = cells.ny, nz = cells.nz;
  const bool split_owned = (owned_x_end > owned_x_begin) &&
                           (owned_x_begin >= 0) && (owned_x_end <= nx) &&
                           (owned_x_begin > 0 || owned_x_end < nx);
  const int x_lo = split_owned ? owned_x_begin : 0;
  const int x_hi = split_owned ? owned_x_end : nx;
  const double h = double(cells.spacing);
  const std::size_t count = cells.size();

  int substeps = forced_substeps;
  if (substeps <= 0) {
    const double max_cfl = plic_detail::max_face_cfl(velocity, dt, h);
    if (max_cfl == 0.0) return;
    substeps = plic_detail::substep_count(max_cfl);
  }
  const double sub_dt = double(dt) / double(substeps);
  const double dt_over_h = sub_dt / h;

  std::vector<double> f(count);
  for (std::size_t idx = 0; idx < count; ++idx)
    f[idx] = std::clamp(double(volume_fraction.values[idx]), 0.0, 1.0);

  std::vector<double> c_ref(count);
  std::vector<PlicPlane> planes(count);
  Field3D f_field(cells);

  const auto flux_from_cell = [&](std::size_t donor, int axis, double c_mag,
                                  bool positive_side) {
    if (c_mag <= 1e-12) return f[donor] * c_mag;
    const double fd = f[donor];
    if (fd <= kEmptyThreshold) return 0.0;
    if (fd >= kFullThreshold) return c_mag;
    const auto &plane = planes[donor];
    if (!plane.valid) return fd * c_mag;
    std::array<double, 3> n_scaled = plane.normal;
    n_scaled[axis] *= c_mag;
    const double alpha_scaled =
        positive_side ? (plane.alpha - plane.normal[axis] * (1.0 - c_mag))
                      : plane.alpha;
    return c_mag * plic_volume_from_alpha(n_scaled, alpha_scaled);
  };

  // Precompute which cells are discretely divergence-free so the Weymouth-Yue
  // dilation term c_ref * (du + dv + dw) only activates where it sums to zero
  // (preventing non-conservative volume loss in extrapolated air-band cells).
  std::vector<uint8_t> div_free(count, 0);
  constexpr double div_free_tol = 1e-6;
  for (int k = 0; k < nz; ++k) {
    for (int j = 0; j < ny; ++j) {
      for (int i = 0; i < nx; ++i) {
        const double div_dt =
            ((double(velocity.u(i + 1, j, k)) - velocity.u(i, j, k)) +
             (double(velocity.v(i, j + 1, k)) - velocity.v(i, j, k)) +
             (double(velocity.w(i, j, k + 1)) - velocity.w(i, j, k))) *
            dt_over_h;
        if (std::abs(div_dt) <= div_free_tol)
          div_free[cells.index(i, j, k)] = 1;
      }
    }
  }

  for (int sub = 0; sub < substeps; ++sub) {
    for (std::size_t idx = 0; idx < count; ++idx)
      c_ref[idx] = (div_free[idx] && f[idx] > 0.5) ? 1.0 : 0.0;
    std::vector<double> carry(count, 0.0);

    std::array<int, 3> axis_order{};
    if (split_owned) {
      // Run x first while both peers hold identical 2-cell halos across the
      // seam, then alternate y/z order.
      axis_order = ((step_index + sub) % 2 == 0) ? std::array{0, 1, 2}
                                                 : std::array{0, 2, 1};
    } else {
      const int first_axis = (step_index + sub) % 3;
      axis_order = {first_axis, (first_axis + 1) % 3, (first_axis + 2) % 3};
    }
    for (int axis : axis_order) {
      for (std::size_t idx = 0; idx < count; ++idx)
        f_field.values[idx] = static_cast<float>(f[idx]);

      // Reconstruct PLIC planes for mixed cells that have at least one
      // wet/mixed neighbor. Isolated single-cell sub-grid droplets use upwind
      // fd * c_mag so wall-ghost normal clamping cannot pin them to a solid
      // wall.
      const std::array<int, 6> nb_offsets{-1, 1, -nx, nx, -nx * ny, nx * ny};
      for (int k = 0; k < nz; ++k) {
        for (int j = 0; j < ny; ++j) {
          for (int i = 0; i < nx; ++i) {
            const std::size_t idx = cells.index(i, j, k);
            if (f[idx] > kEmptyThreshold && f[idx] < kFullThreshold) {
              const std::array<bool, 6> valid{
                  i > 0, i + 1 < nx, j > 0, j + 1 < ny, k > 0, k + 1 < nz};
              bool has_wet_neighbor = false;
              for (int d = 0; d < 6; ++d) {
                if (valid[d] && f[idx + nb_offsets[d]] >= 0.5) {
                  has_wet_neighbor = true;
                  break;
                }
              }
              if (has_wet_neighbor || f[idx] >= 0.5) {
                const auto n = estimate_youngs_normal(f_field, i, j, k);
                planes[idx] =
                    PlicPlane{n, plic_alpha_from_volume(n, f[idx]), true};
              } else {
                planes[idx] = PlicPlane{};
              }
            } else {
              planes[idx] = PlicPlane{};
            }
          }
        }
      }

      std::vector<double> df(count, 0.0);
      if (axis == 0) {
        for (int k = 0; k < nz; ++k) {
          for (int j = 0; j < ny; ++j) {
            for (int i = 1; i < nx; ++i) {
              const double c = double(velocity.u(i, j, k)) * dt_over_h;
              if (c == 0.0) continue;
              const std::size_t left = cells.index(i - 1, j, k);
              const std::size_t right = cells.index(i, j, k);
              const double q = (c > 0.0) ? flux_from_cell(left, 0, c, true)
                                         : -flux_from_cell(right, 0, -c, false);
              df[left] -= q;
              df[right] += q;
            }
            for (int i = 0; i < nx; ++i) {
              const std::size_t idx = cells.index(i, j, k);
              const double du = (double(velocity.u(i + 1, j, k)) -
                                 double(velocity.u(i, j, k))) *
                                dt_over_h;
              df[idx] += c_ref[idx] * du;
            }
          }
        }
      } else if (axis == 1) {
        for (int k = 0; k < nz; ++k) {
          for (int i = 0; i < nx; ++i) {
            for (int j = 1; j < ny; ++j) {
              const double c = double(velocity.v(i, j, k)) * dt_over_h;
              if (c == 0.0) continue;
              const std::size_t lower = cells.index(i, j - 1, k);
              const std::size_t upper = cells.index(i, j, k);
              const double q = (c > 0.0) ? flux_from_cell(lower, 1, c, true)
                                         : -flux_from_cell(upper, 1, -c, false);
              df[lower] -= q;
              df[upper] += q;
            }
            for (int j = 0; j < ny; ++j) {
              const std::size_t idx = cells.index(i, j, k);
              const double dv = (double(velocity.v(i, j + 1, k)) -
                                 double(velocity.v(i, j, k))) *
                                dt_over_h;
              df[idx] += c_ref[idx] * dv;
            }
          }
        }
      } else {
        for (int j = 0; j < ny; ++j) {
          for (int i = 0; i < nx; ++i) {
            for (int k = 1; k < nz; ++k) {
              const double c = double(velocity.w(i, j, k)) * dt_over_h;
              if (c == 0.0) continue;
              const std::size_t back = cells.index(i, j, k - 1);
              const std::size_t front = cells.index(i, j, k);
              const double q = (c > 0.0) ? flux_from_cell(back, 2, c, true)
                                         : -flux_from_cell(front, 2, -c, false);
              df[back] -= q;
              df[front] += q;
            }
            for (int k = 0; k < nz; ++k) {
              const std::size_t idx = cells.index(i, j, k);
              const double dw = (double(velocity.w(i, j, k + 1)) -
                                 double(velocity.w(i, j, k))) *
                                dt_over_h;
              df[idx] += c_ref[idx] * dw;
            }
          }
        }
      }

      for (std::size_t idx = 0; idx < count; ++idx) {
        const double raw = f[idx] + df[idx] + carry[idx];
        f[idx] = std::clamp(raw, 0.0, 1.0);
        carry[idx] = raw - f[idx];
      }
    }

    // Conservatively redistribute any residual substep overshoot/undershoot
    // outward ring-by-ring via BFS within [x_lo, x_hi) until absorbed by
    // nearest unsaturated cells, guaranteeing exact owned-volume conservation.
    const std::array<int, 6> nb_offsets{-1, 1, -nx, nx, -nx * ny, nx * ny};
    for (int sk = 0; sk < nz; ++sk) {
      for (int sj = 0; sj < ny; ++sj) {
        for (int si = x_lo; si < x_hi; ++si) {
          const std::size_t seed = cells.index(si, sj, sk);
          double rem = carry[seed];
          if (std::abs(rem) <= kZeroTol) continue;
          std::vector<uint8_t> visited(count, 0);
          std::vector<std::size_t> ring{seed};
          visited[seed] = 1;
          const bool positive = rem > 0.0;
          double remaining = std::abs(rem);
          while (remaining > kZeroTol && !ring.empty()) {
            std::vector<std::size_t> next_ring;
            double capacity = 0.0;
            for (std::size_t c : ring) {
              const int i = int(c % nx);
              const int j = int((c / nx) % ny);
              const int k = int(c / (nx * ny));
              const std::array<bool, 6> valid{
                  i > x_lo, i + 1 < x_hi, j > 0, j + 1 < ny, k > 0, k + 1 < nz};
              for (int d = 0; d < 6; ++d) {
                if (!valid[d]) continue;
                const std::size_t nb = c + nb_offsets[d];
                if (visited[nb]) continue;
                visited[nb] = 1;
                next_ring.push_back(nb);
                capacity += positive ? (1.0 - f[nb]) : f[nb];
              }
            }
            if (capacity > kZeroTol) {
              const double take = std::min(remaining, capacity);
              const double scale = take / capacity;
              for (std::size_t nb : next_ring) {
                const double room = positive ? (1.0 - f[nb]) : f[nb];
                f[nb] = std::clamp(
                    f[nb] + (positive ? 1.0 : -1.0) * scale * room, 0.0, 1.0);
              }
              remaining -= take;
            }
            ring = std::move(next_ring);
          }
        }
      }
    }
  }

  for (std::size_t idx = 0; idx < count; ++idx)
    volume_fraction.values[idx] = static_cast<float>(f[idx]);
}

void extrapolate_air_velocity(MacGrid &grid, int layers) {
  if (layers <= 0) return;
  const auto &cells = grid.cells;
  const int nx = cells.nx, ny = cells.ny;
  const int plane_stride = nx * ny;
  const std::array<int, 3> cell_strides{1, nx, plane_stride};
  const std::array<Field3D *, 3> faces{&grid.velocity.u, &grid.velocity.v,
                                       &grid.velocity.w};
  for (int axis = 0; axis < 3; ++axis) {
    auto &face = *faces[axis];
    const auto &lat = face.lattice;
    const std::array<int, 3> sizes{lat.nx, lat.ny, lat.nz};
    std::vector<int> layer_id(face.values.size(), 0);
    for (int k = 0; k < lat.nz; ++k) {
      for (int j = 0; j < lat.ny; ++j) {
        for (int i = 0; i < lat.nx; ++i) {
          const std::array<int, 3> pos{i, j, k};
          if (pos[axis] == 0 || pos[axis] == sizes[axis] - 1) {
            // Solid wall faces are locked and must NOT seed zero velocities
            // into air (which would erase ballistic droplets near walls).
            layer_id[lat.index(i, j, k)] = -1;
            continue;
          }
          const std::size_t c = cells.index(i, j, k);
          if (grid.cell_types[c] == CellType::fluid ||
              grid.cell_types[c - cell_strides[axis]] == CellType::fluid)
            layer_id[lat.index(i, j, k)] = 1;
        }
      }
    }
    for (int step = 1; step <= layers; ++step) {
      for (int k = 0; k < lat.nz; ++k) {
        for (int j = 0; j < lat.ny; ++j) {
          for (int i = 0; i < lat.nx; ++i) {
            const std::array<int, 3> pos{i, j, k};
            if (pos[axis] == 0 || pos[axis] == sizes[axis] - 1) continue;
            const std::size_t idx = lat.index(i, j, k);
            if (layer_id[idx] != 0) continue;
            double sum = 0.0;
            int n = 0;
            for (int d = 0; d < 3; ++d) {
              for (int off : {-1, 1}) {
                auto nb = pos;
                nb[d] += off;
                if (nb[d] < 0 || nb[d] >= sizes[d]) continue;
                const std::size_t nidx = lat.index(nb[0], nb[1], nb[2]);
                if (layer_id[nidx] == step) {
                  sum += double(face.values[nidx]);
                  ++n;
                }
              }
            }
            if (n > 0) {
              face.values[idx] = static_cast<float>(sum / double(n));
              layer_id[idx] = step + 1;
            }
          }
        }
      }
    }
  }
}

void extend_air_velocity_divergence_free(MacGrid &grid, int band_layers) {
  if (band_layers <= 0) return;
  extrapolate_air_velocity(grid, band_layers + 1);
  const auto &cells = grid.cells;
  const int nx = cells.nx, ny = cells.ny, nz = cells.nz;
  const int plane_stride = nx * ny;
  const std::size_t count = cells.size();

  // Step 2: Identify air-band cells (air cells within `band_layers` of any
  // fluid cell or with F > 0).
  std::vector<int> dist(count, -1);
  std::vector<std::size_t> queue;
  queue.reserve(count);
  for (std::size_t idx = 0; idx < count; ++idx) {
    if (grid.cell_types[idx] == CellType::fluid) {
      dist[idx] = 0;
      queue.push_back(idx);
    }
  }
  const std::array<int, 6> offsets{-1, 1, -nx, nx, -plane_stride, plane_stride};
  for (std::size_t q_head = 0; q_head < queue.size(); ++q_head) {
    const std::size_t c = queue[q_head];
    if (dist[c] >= band_layers) continue;
    const int i = int(c % nx);
    const int j = int((c / nx) % ny);
    const int k = int(c / plane_stride);
    const std::array<bool, 6> valid{i > 0,      i + 1 < nx, j > 0,
                                    j + 1 < ny, k > 0,      k + 1 < nz};
    for (int f = 0; f < 6; ++f) {
      if (!valid[f]) continue;
      const std::size_t nb = c + offsets[f];
      if (dist[nb] < 0) {
        dist[nb] = dist[c] + 1;
        queue.push_back(nb);
      }
    }
  }

  std::vector<uint8_t> in_band(count, 0);
  for (std::size_t idx = 0; idx < count; ++idx) {
    if (grid.cell_types[idx] == CellType::air && dist[idx] >= 1 &&
        dist[idx] <= band_layers) {
      in_band[idx] = 1;
    }
  }

  // Step 3: Solve divergence-free projection per connected component of
  // `in_band` (so enclosed air pockets like a 1-cell ceiling gap get their own
  // pure-Neumann gauge while open bands anchor via Dirichlet q = 0 at outer air
  // neighbors).
  std::vector<int> component_of(count, -1);
  auto &[u, v, w] = grid.velocity;
  const double h = double(cells.spacing);
  const auto divergence_at = [&](int i, int j, int k) {
    return ((double(u(i + 1, j, k)) - u(i, j, k)) +
            (double(v(i, j + 1, k)) - v(i, j, k)) +
            (double(w(i, j, k + 1)) - w(i, j, k))) /
           h;
  };

  for (std::size_t seed = 0; seed < count; ++seed) {
    if (!in_band[seed] || component_of[seed] >= 0) continue;
    std::vector<std::array<int, 3>> comp_cells;
    std::vector<int> local_idx(count, -1);
    std::vector<std::size_t> bfs{seed};
    component_of[seed] = 1;
    for (std::size_t head = 0; head < bfs.size(); ++head) {
      const std::size_t c = bfs[head];
      const int i = int(c % nx);
      const int j = int((c / nx) % ny);
      const int k = int(c / plane_stride);
      local_idx[c] = int(comp_cells.size());
      comp_cells.push_back({i, j, k});
      const std::array<bool, 6> valid{i > 0,      i + 1 < nx, j > 0,
                                      j + 1 < ny, k > 0,      k + 1 < nz};
      for (int f = 0; f < 6; ++f) {
        if (!valid[f]) continue;
        const std::size_t nb = c + offsets[f];
        if (in_band[nb] && component_of[nb] < 0) {
          component_of[nb] = 1;
          bfs.push_back(nb);
        }
      }
    }

    const int sentinel = int(comp_cells.size());
    struct AirEq {
      std::array<int, 6> neighbor{};
      std::array<double, 6> coeff{};
      double diagonal = 0.0;
      double inv_diagonal = 0.0;
    };
    std::vector<AirEq> eqs(comp_cells.size());
    std::vector<double> rhs(comp_cells.size(), 0.0);
    bool has_open_air_neighbor = false;

    for (std::size_t ci = 0; ci < comp_cells.size(); ++ci) {
      const auto [i, j, k] = comp_cells[ci];
      const std::size_t c = cells.index(i, j, k);
      const std::array<bool, 6> valid{i > 0,      i + 1 < nx, j > 0,
                                      j + 1 < ny, k > 0,      k + 1 < nz};
      AirEq eq;
      for (int f = 0; f < 6; ++f) {
        eq.neighbor[f] = sentinel;
        eq.coeff[f] = 0.0;
        if (!valid[f]) continue;  // Wall face: locked Neumann.
        const std::size_t nb = c + offsets[f];
        if (grid.cell_types[nb] == CellType::fluid)
          continue;  // Fluid-adjacent face: locked Neumann.
        if (local_idx[nb] >= 0) {
          eq.neighbor[f] = local_idx[nb];
          eq.coeff[f] = 1.0;
        } else {
          // Outer air cell outside the narrow band: Dirichlet q = 0.
          eq.coeff[f] = 1.0;
          has_open_air_neighbor = true;
        }
      }
      for (double coeff : eq.coeff) eq.diagonal += coeff;
      eq.inv_diagonal = (eq.diagonal > 0.0) ? (1.0 / eq.diagonal) : 0.0;
      eqs[ci] = eq;
      rhs[ci] = -divergence_at(i, j, k);
    }

    // Skip pinched or single-cell pockets (diagonal <= 1) where forcing
    // div = 0 through a single unlocked face would create an unphysical jet.
    if (std::ranges::any_of(eqs,
                            [](const AirEq &e) { return e.diagonal <= 1.0; })) {
      continue;
    }

    const bool sealed = !has_open_air_neighbor;
    const auto gauge = [&](std::vector<double> &vals) {
      double sum = 0.0;
      for (std::size_t ci = 0; ci < comp_cells.size(); ++ci) sum += vals[ci];
      const double mean = sum / double(comp_cells.size());
      for (std::size_t ci = 0; ci < comp_cells.size(); ++ci) vals[ci] -= mean;
    };
    const auto apply = [&](const auto &in, auto &out) {
      double dot = 0.0;
      for (std::size_t ci = 0; ci < comp_cells.size(); ++ci) {
        const auto &row = eqs[ci];
        double val = row.diagonal * in[ci];
        for (int f = 0; f < 6; ++f) val -= row.coeff[f] * in[row.neighbor[f]];
        out[ci] = val;
        dot += in[ci] * val;
      }
      return dot;
    };
    const auto inv_diag = [&](std::size_t ci) { return eqs[ci].inv_diagonal; };

    std::vector<double> q(comp_cells.size(), 0.0);
    if (!pressure_cg::solve(q, std::move(rhs), apply, inv_diag, sealed, gauge,
                            projection_tolerance, projection_max_iterations,
                            false)) {
      continue;
    }

    // Update only unlocked air-band faces.
    for (std::size_t ci = 0; ci < comp_cells.size(); ++ci) {
      const auto [i, j, k] = comp_cells[ci];
      const auto &row = eqs[ci];
      const auto corr = [&](int f) {
        const int other = row.neighbor[f];
        const double q_other = (other != sentinel) ? q[other] : 0.0;
        return static_cast<float>(h * row.coeff[f] * (q[ci] - q_other));
      };
      if (row.coeff[0] > 0.0) u(i, j, k) -= corr(0);
      if (row.coeff[2] > 0.0) v(i, j, k) -= corr(2);
      if (row.coeff[4] > 0.0) w(i, j, k) -= corr(4);
      if (row.coeff[1] > 0.0 && row.neighbor[1] == sentinel)
        u(i + 1, j, k) += corr(1);
      if (row.coeff[3] > 0.0 && row.neighbor[3] == sentinel)
        v(i, j + 1, k) += corr(3);
      if (row.coeff[5] > 0.0 && row.neighbor[5] == sentinel)
        w(i, j, k + 1) += corr(5);
    }
  }
}

}  // namespace flip
