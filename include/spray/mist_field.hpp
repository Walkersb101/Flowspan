#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <numeric>
#include <stdexcept>
#include <vector>

#include "sim/lattice.hpp"

namespace spray {

struct MistOptions {
  float settling_speed_ms =
      0.08f;  // Stokes settling speed for ~50 um droplets.
  float dissipation_rate_s = 0.35f;  // Evaporation rate in inverse seconds.
  float diffusion_m2_s = 0.002f;     // Turbulent diffusivity.
  float max_density = 1.0f;
};

class MistField {
 public:
  explicit MistField(sim::Lattice3D lattice, MistOptions options = {})
      : options_(validate(options)),
        density_(lattice),
        advected_(lattice),
        solid_(lattice.size()) {}

  void clear() { std::ranges::fill(density_.values, 0.0f); }

  // Splat a density increment, partitioned over the neighboring cell centers.
  void add_density(std::array<float, 3> world_pos, float amount) {
    if (!std::isfinite(amount))
      throw std::invalid_argument("Mist density increment must be finite");
    visit_stencil(grid_position(world_pos), [&](auto index, double weight) {
      float &density = density_.values[index];
      density = std::clamp(density + amount * weight, 0.0,
                           double(options_.max_density));
    });
  }

  float sample(std::array<float, 3> world_pos) const {
    return interpolate(grid_position(world_pos),
                       [&](auto index) { return density_.values[index]; });
  }

  // Callbacks take a world-space cell center (m). The air sampler returns a
  // three-component velocity (m/s) and the solid query returns a boolean.
  template <typename AirSampler, typename SolidQuery>
  void step(float dt, const AirSampler &sample_air,
            const SolidQuery &is_solid) {
    if (!std::isfinite(dt) || dt <= 0.0f)
      throw std::invalid_argument("Mist timestep must be finite and positive");

    const auto &lattice = density_.lattice;
    for (auto [i, j, k] : lattice.cells())
      solid_[lattice.index(i, j, k)] =
          is_solid(lattice.position(i, j, k, kCellCenter));

    // Read only the previous density and the current solid mask during
    // advection.
    const double dt_over_spacing = double(dt) / lattice.spacing;
    for (auto [i, j, k] : lattice.cells()) {
      const auto index = lattice.index(i, j, k);
      advected_.values[index] = 0.0f;
      if (solid_[index]) continue;

      const auto air = sample_air(lattice.position(i, j, k, kCellCenter));
      if (!std::isfinite(air[0]) || !std::isfinite(air[1]) ||
          !std::isfinite(air[2]))
        throw std::invalid_argument("Mist air velocity must be finite");
      const std::array departure{
          i + 0.5 - dt_over_spacing * air[0],
          j + 0.5 -
              dt_over_spacing * (double(air[1]) - options_.settling_speed_ms),
          k + 0.5 - dt_over_spacing * air[2]};
      advected_.values[index] = interpolate(departure, [&](auto source) {
        return solid_[source] ? 0.0f : density_.values[source];
      });
    }

    // For a 3D six-face stencil, D*dt/h² <= 1/6 keeps all weights
    // nonnegative. Omit flux across solid faces and the lattice boundary.
    const double spacing = lattice.spacing;
    const double diffusion_weight =
        std::min(double(options_.diffusion_m2_s) * dt / (spacing * spacing),
                 1.0 / kFaceOffsets.size());
    const double decay = std::exp(-double(options_.dissipation_rate_s) * dt);
    for (auto [i, j, k] : lattice.cells()) {
      const auto index = lattice.index(i, j, k);
      const double center = advected_.values[index];
      double neighbor_sum = 0.0;
      int neighbor_count = 0;
      if (!solid_[index] && diffusion_weight > 0.0) {
        for (auto [di, dj, dk] : kFaceOffsets) {
          if (!contains(i + di, j + dj, k + dk)) continue;
          const auto neighbor = lattice.index(i + di, j + dj, k + dk);
          if (solid_[neighbor]) continue;
          neighbor_sum += advected_.values[neighbor];
          ++neighbor_count;
        }
      }
      density_.values[index] =
          decay * ((1.0 - neighbor_count * diffusion_weight) * center +
                   diffusion_weight * neighbor_sum);
    }
  }

  // Integrate cell-center density over the cell volumes (m³).
  double total_mass() const {
    const double spacing = density_.lattice.spacing;
    return std::accumulate(density_.values.begin(), density_.values.end(),
                           0.0) *
           spacing * spacing * spacing;
  }

  const sim::Field3D &density() const { return density_; }

  float max_density() const {
    return *std::ranges::max_element(density_.values);
  }

  void write_mist_ply(const std::filesystem::path &path,
                      float threshold = 0.01f) const {
    if (!std::isfinite(threshold) || threshold < 0.0f)
      throw std::invalid_argument(
          "Mist export threshold must be finite and nonnegative");
    const auto active = [threshold](float density) {
      return density > 0.0f && density >= threshold;
    };
    if (path.has_parent_path())
      std::filesystem::create_directories(path.parent_path());
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    if (!out)
      throw std::runtime_error("Failed to open PLY output: " + path.string());

    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<float>::max_digits10)
        << "ply\n"
        << "format ascii 1.0\n"
        << "element vertex " << std::ranges::count_if(density_.values, active)
        << "\n"
        << "property float x\n"
        << "property float y\n"
        << "property float z\n"
        << "property float density\n"
        << "property float radius\n"
        << "end_header\n";

    const auto &lattice = density_.lattice;
    // A radius of one cell spacing overlaps neighboring volume points.
    for (auto [i, j, k] : lattice.cells()) {
      const float density = density_(i, j, k);
      if (!active(density)) continue;
      const auto [x, y, z] = lattice.position(i, j, k, kCellCenter);
      out << x << ' ' << y << ' ' << z << ' ' << density << ' '
          << lattice.spacing << '\n';
    }
    out.close();
    if (!out)
      throw std::runtime_error("Failed while writing PLY output: " +
                               path.string());
  }

 private:
  static constexpr std::array<float, 3> kCellCenter{0.5f, 0.5f, 0.5f};
  static constexpr std::array<std::array<int, 3>, 6> kFaceOffsets{{
      {-1, 0, 0},
      {1, 0, 0},
      {0, -1, 0},
      {0, 1, 0},
      {0, 0, -1},
      {0, 0, 1},
  }};

  static MistOptions validate(MistOptions options) {
    for (float value : {options.settling_speed_ms, options.dissipation_rate_s,
                        options.diffusion_m2_s, options.max_density}) {
      if (!std::isfinite(value) || value < 0.0f)
        throw std::invalid_argument(
            "Mist options must be finite and nonnegative");
    }
    return options;
  }

  bool contains(int i, int j, int k) const {
    const auto &lattice = density_.lattice;
    return i >= 0 && i < lattice.nx && j >= 0 && j < lattice.ny && k >= 0 &&
           k < lattice.nz;
  }

  std::array<double, 3> grid_position(std::array<float, 3> world_pos) const {
    const auto &lattice = density_.lattice;
    return {(double(world_pos[0]) - lattice.origin[0]) / lattice.spacing,
            (double(world_pos[1]) - lattice.origin[1]) / lattice.spacing,
            (double(world_pos[2]) - lattice.origin[2]) / lattice.spacing};
  }

  // The lattice is half-open at its upper faces. Within the outer half-cell
  // extend the nearest cell-center value to the face. Splats use the same
  // weights.
  template <typename Visitor>
  void visit_stencil(std::array<double, 3> position, Visitor visit) const {
    const auto &lattice = density_.lattice;
    const std::array extents{lattice.nx, lattice.ny, lattice.nz};
    std::array<int, 3> lower{}, upper{};
    std::array<double, 3> fraction{};
    for (std::size_t axis = 0; axis < extents.size(); ++axis) {
      if (!(position[axis] >= 0.0 && position[axis] < extents[axis])) return;
      const double center_index = std::clamp(position[axis] - kCellCenter[axis],
                                             0.0, double(extents[axis] - 1));
      lower[axis] = int(center_index);
      upper[axis] = std::min(lower[axis] + 1, extents[axis] - 1);
      fraction[axis] = center_index - lower[axis];
    }
    const auto [x0, y0, z0] = lower;
    const auto [x1, y1, z1] = upper;
    const auto [fx, fy, fz] = fraction;
    const std::array wx{1.0 - fx, fx}, wy{1.0 - fy, fy}, wz{1.0 - fz, fz};
    const std::array x{x0, x1}, y{y0, y1}, z{z0, z1};
    for (int k = 0; k < 2; ++k)
      for (int j = 0; j < 2; ++j)
        for (int i = 0; i < 2; ++i) {
          const double weight = wx[i] * wy[j] * wz[k];
          if (weight > 0.0) visit(lattice.index(x[i], y[j], z[k]), weight);
        }
  }

  template <typename CellValue>
  float interpolate(std::array<double, 3> position, CellValue value) const {
    double result = 0.0;
    visit_stencil(position, [&](auto index, double weight) {
      result += weight * value(index);
    });
    return static_cast<float>(result);
  }

  MistOptions options_;
  sim::Field3D density_;
  sim::Field3D advected_;
  std::vector<unsigned char> solid_;
};

}  // namespace spray
