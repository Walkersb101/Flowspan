#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

#include "flip/plic.hpp"
#include "flip/simulation.hpp"

namespace {
constexpr double kCellCenter = 0.5;
constexpr double kDepth = 2.0;
constexpr double kHeight = 3.0;
constexpr double kSpan = 1.0;
constexpr double kCenter = 20.0;
constexpr double kEnvelopeWidth = 4.0;
constexpr double kEnvelopeExtent = 3.0 * kEnvelopeWidth;
constexpr double kReferenceLeft = -96.0;
constexpr double kReferenceRight = 120.0;
constexpr double kCheckLeft = -120.0;
constexpr double kCheckRight = 144.0;
constexpr double kWavelength = 16.0;
constexpr double kWaveNumber = 2 * std::numbers::pi / kWavelength;
constexpr double kAmplitude = 0.075;
constexpr int kSamples = 2;
constexpr double kGravity = -double(flip::earth_gravity_ms2[1]);
constexpr double kDuration = 36.0;
constexpr double kRestDuration = 1.0;
constexpr double kRestSpeedLimit = 1e-3;
constexpr double kSpeedLimit = 0.6;
// Allow a failed physical bound to remain visible in the comparison.
constexpr double kAbortSpeed = 3.0;
// Energy per unit density above the fixed aligned column datum.
constexpr double kPeakEnergyRatioLimit = 4.0;
constexpr double kProbeWidth = 1.5;
constexpr std::array kProbes{8.0, 10.0, 12.0};

using Velocity = std::array<double, 3>;

struct WaveSample {
  double elevation_m = 0.0;
  Velocity velocity_ms{};
};

using WaveSampler = WaveSample (*)(double, double, double);

WaveSample still(double, double, double) { return {0.0, {}}; }

WaveSample packet(double x, double, double depth) {
  const double offset = x - kCenter;
  if (std::abs(offset) >= kEnvelopeExtent) return still(0.0, 0.0, 0.0);
  const double envelope = std::exp(-0.5 * std::pow(offset / kEnvelopeWidth, 2));
  const double phase = kWaveNumber * offset;
  const double eta = kAmplitude * envelope * std::cos(phase);
  const double y = std::clamp(kDepth + eta - depth, 0.0, kDepth);
  const double omega =
      std::sqrt(kGravity * kWaveNumber * std::tanh(kWaveNumber * kDepth));
  const double scale =
      kAmplitude * omega * envelope / std::sinh(kWaveNumber * kDepth);
  // Left-going Airy carrier with a finite envelope. The two monolithic
  // tanks measure the transient content introduced by the envelope.
  return {eta,
          {-scale * std::cosh(kWaveNumber * y) * std::cos(phase),
           -scale * std::sinh(kWaveNumber * y) * std::sin(phase), 0.0}};
}

double grid_upper(const sim::Lattice3D &cells, int axis) {
  const std::array extents{cells.nx, cells.ny, cells.nz};
  return cells.origin[axis] + double(extents[axis]) * cells.spacing;
}

int cell_index(double coordinate, double origin, double spacing, int extent) {
  const double index = std::max(0.0, (coordinate - origin) / spacing);
  return static_cast<int>(std::min(index, double(extent - 1)));
}

Velocity checked_velocity(const Velocity &velocity) {
  const auto [u, v, w] = velocity;
  const double speed = std::hypot(u, v, w);
  if (!std::isfinite(speed) || speed > std::numeric_limits<float>::max())
    throw std::invalid_argument("Wave velocity exceeds FLIP's finite range");
  return velocity;
}

struct WaveColumn {
  double surface_y = 0.0;
  Velocity surface_velocity{};
  std::vector<Velocity> layer_velocity;
};

struct WaveField {
  const sim::Lattice3D &cells;
  std::vector<WaveColumn> columns;

  WaveField(const sim::Lattice3D &lattice, double sea_level, WaveSampler sample)
      : cells(lattice) {
    columns.reserve(std::size_t(cells.nx) * cells.nz);
    const double bottom = cells.origin[1];
    const double h = cells.spacing;
    const double top = grid_upper(cells, 1);
    for (int k = 0; k < cells.nz; ++k) {
      for (int i = 0; i < cells.nx; ++i) {
        const double x = cells.origin[0] + (i == 0 ? 0.0 : i + kCellCenter) * h;
        const double z = cells.origin[2] + (k + kCellCenter) * h;
        const auto surface = sample(x, z, 0.0);
        const double surface_y = sea_level + surface.elevation_m;
        if (!std::isfinite(surface_y))
          throw std::invalid_argument("Wave surface must be finite");
        WaveColumn column{std::clamp(surface_y, bottom, top),
                          checked_velocity(surface.velocity_ms),
                          {}};
        const int wet_layers = static_cast<int>(std::min(
            double(cells.ny), std::ceil((column.surface_y - bottom) / h)));
        column.layer_velocity.reserve(std::size_t(wet_layers));
        for (int j = 0; j < wet_layers; ++j) {
          const double lower_y = bottom + j * h;
          const double upper_y = std::min(lower_y + h, column.surface_y);
          const double depth = surface_y - std::midpoint(lower_y, upper_y);
          column.layer_velocity.push_back(
              depth > 0.0 ? checked_velocity(sample(x, z, depth).velocity_ms)
                          : column.surface_velocity);
        }
        columns.push_back(std::move(column));
      }
    }
  }

  const WaveColumn &column(int i, int k) const {
    return columns[std::size_t(k) * cells.nx + i];
  }

  Velocity velocity(const WaveColumn &col, double y) const {
    if (!(y < col.surface_y) || col.layer_velocity.empty())
      return col.surface_velocity;
    const auto j = cell_index(y, cells.origin[1], cells.spacing,
                              static_cast<int>(col.layer_velocity.size()));
    return col.layer_velocity[std::size_t(j)];
  }
};

sim::Particles seed_markers(const sim::Lattice3D &cells, const WaveField &wave,
                            int samples) {
  sim::Particles particles;
  const double h = cells.spacing;
  const auto [left, bottom, front] = cells.origin;
  const double d = h / samples;
  for (int k = 0; k < cells.nz; ++k) {
    for (int i = 0; i < cells.nx; ++i) {
      const auto &col = wave.column(i, k);
      const double depth = col.surface_y - bottom;
      const auto layers = static_cast<std::size_t>(std::round(depth / d));
      for (std::size_t j = 0; j < layers; ++j) {
        const double y = bottom + (double(j) + kCellCenter) * (depth / layers);
        const auto [u, v, w] = wave.velocity(col, y);
        for (int sz = 0; sz < samples; ++sz) {
          for (int sx = 0; sx < samples; ++sx) {
            particles.x.push_back(
                static_cast<float>(left + i * h + (sx + kCellCenter) * d));
            particles.y.push_back(static_cast<float>(y));
            particles.z.push_back(
                static_cast<float>(front + k * h + (sz + kCellCenter) * d));
            particles.vx.push_back(static_cast<float>(u));
            particles.vy.push_back(static_cast<float>(v));
            particles.vz.push_back(static_cast<float>(w));
          }
        }
      }
    }
  }
  particles.ensure_affine_storage();
  return particles;
}

void initialize_tank(flip::Simulation &water, WaveSampler sample) {
  const WaveField wave(water.grid.cells, kDepth, sample);
  water.particles = seed_markers(water.grid.cells, wave, kSamples);
  water.grid.clear();
  flip::initialize_volume_fraction(
      water.grid.volume_fraction, [sample](double x, double z) {
        return kDepth + sample(x, z, 0.0).elevation_m;
      });
  water.transfer_particles_to_grid();
  std::vector<flip::PlicPlane> planes;
  flip::reconstruct_plic(water.grid.volume_fraction, planes, water.grid.phi,
                         water.grid.cell_types);
  water.grid.enforce_walls();
  water.timings = {};
}

struct Case {
  std::string_view name;
  double left;
  double right;
  bool still_only;
};

constexpr std::array kCases{
    Case{"rest", kReferenceLeft, kReferenceRight, true},
    Case{"reference", kReferenceLeft, kReferenceRight, false},
    Case{"extended_reference", kCheckLeft, kCheckRight, false}};

struct PressureGeometry {
  std::size_t wet_air_faces = 0;
  std::size_t fallback_faces = 0;
  std::size_t newly_wet = 0;
  std::size_t newly_dry = 0;
};

// The grid retains the geometry the latest pressure solve used.
PressureGeometry measure_pressure_geometry(
    const flip::MacGrid &grid, std::vector<flip::CellType> &previous) {
  PressureGeometry result;
  const auto &cells = grid.cells;
  const auto &types = grid.cell_types;
  const auto &phi = grid.phi.values;
  const auto tally_face = [&](std::size_t a, std::size_t b) {
    if (types[a] == types[b]) return;
    ++result.wet_air_faces;
    const bool a_wet = types[a] == flip::CellType::fluid;
    if (!(phi[a_wet ? a : b] < 0 && phi[a_wet ? b : a] >= 0))
      ++result.fallback_faces;
  };
  for (const auto [i, j, k] : cells.cells()) {
    const auto cell = cells.index(i, j, k);
    if (!previous.empty() && types[cell] != previous[cell]) {
      if (types[cell] == flip::CellType::fluid)
        ++result.newly_wet;
      else
        ++result.newly_dry;
    }
    if (i + 1 < cells.nx) tally_face(cell, cells.index(i + 1, j, k));
    if (j + 1 < cells.ny) tally_face(cell, cells.index(i, j + 1, k));
    if (k + 1 < cells.nz) tally_face(cell, cells.index(i, j, k + 1));
  }
  previous.assign(types.begin(), types.end());
  return result;
}

struct Probe {
  double elevation_m = 0;
  double discharge_m2s = 0;
};

void run(const Case &tank, double dx, double dt, bool pic) {
  const sim::Lattice3D grid(int(std::lround((tank.right - tank.left) / dx)),
                            int(kHeight / dx), int(kSpan / dx), float(dx),
                            {float(tank.left), 0, 0});
  flip::Simulation water(grid);
  water.transfer_mode =
      pic ? flip::TransferMode::flip : flip::TransferMode::apic;
  if (pic) water.flip_ratio = 0.0f;

  initialize_tank(water, still);
  const auto count = water.particles.size();
  for (int i = 0; i < int(std::lround(kRestDuration / dt)); ++i)
    water.step(float(dt));
  double rest_speed = 0;
  const auto &rest = water.particles;
  for (std::size_t m = 0; m < rest.size(); ++m)
    rest_speed = std::max(
        rest_speed, std::hypot(double(rest.vx[m]), rest.vy[m], rest.vz[m]));
  if (rest_speed > kRestSpeedLimit || rest.size() != count)
    throw std::runtime_error("Packet tank failed hydrostatic rest");

  const WaveSampler initial = tank.still_only ? still : packet;
  initialize_tank(water, initial);
  const auto &p = water.particles;
  const auto packet_count = p.size();
  const double marker_volume = std::pow(dx / kSamples, 3);
  const double scale = marker_volume / (kSpan * kProbeWidth);
  // Subtract the hydrostatic potential energy of the displaced mass at
  // mean level. The remaining discrete hydrostatic contribution is measured
  // on the matched still-water lattice.
  const double rest_potential =
      -0.5 * kGravity * kDepth * kDepth * (tank.right - tank.left) * kSpan;
  double initial_energy = 0;
  double wave_energy_scale = 0;
  double initial_crest_volume = 0;
  // A positive energy scale from the prescribed packet avoids division by a
  // signed, particle-quadrature-biased difference of hydrostatic energies.
  for (int i = 0; i < grid.nx; ++i) {
    const double x = tank.left + (i + 0.5) * dx;
    const double eta = initial(x, 0, 0).elevation_m;
    wave_energy_scale += 0.5 * kGravity * eta * eta * dx * kSpan;
  }
  std::vector<flip::CellType> previous_types;
  const int steps = int(std::lround(kDuration / dt));
  for (int n = 0; n <= steps; ++n) {
    if (n > 0) water.step(float(dt));
    std::array<Probe, kProbes.size()> probes{};
    double speed_sq = 0;
    double energy = -rest_potential;
    double kinetic_energy = 0;
    for (std::size_t m = 0; m < p.size(); ++m) {
      const double u = p.vx[m], v = p.vy[m], w = p.vz[m];
      const double squared = u * u + v * v + w * w;
      if (!std::isfinite(squared) || !std::isfinite(p.y[m]))
        throw std::runtime_error("Packet tank has a nonfinite marker");
      speed_sq = std::max(speed_sq, squared);
      energy += marker_volume * (0.5 * squared + kGravity * (p.y[m] - kDepth));
      kinetic_energy += 0.5 * marker_volume * squared;
      if (n == 0) {
        wave_energy_scale += 0.5 * marker_volume * squared;
        initial_crest_volume +=
            marker_volume *
            std::max(0.0, 1 - std::abs(p.x[m] - kCenter) / kProbeWidth);
      }
      for (std::size_t q = 0; q < kProbes.size(); ++q) {
        const double weight =
            std::max(0.0, 1 - std::abs(p.x[m] - kProbes[q]) / kProbeWidth);
        probes[q].elevation_m += weight;
        probes[q].discharge_m2s += weight * u;
      }
    }
    if (n == 0) initial_energy = energy;
    if (p.size() != packet_count || p.size() == 0 ||
        speed_sq > kAbortSpeed * kAbortSpeed)
      throw std::runtime_error(
          "Packet lost markers or exceeded the diagnostic abort speed");
    const bool energy_ok = wave_energy_scale == 0.0 ||
                           std::abs(energy - initial_energy) <=
                               kPeakEnergyRatioLimit * wave_energy_scale;
    const bool bounds_pass = speed_sq <= kSpeedLimit * kSpeedLimit && energy_ok;

    const auto geometry = measure_pressure_geometry(water.grid, previous_types);
    for (std::size_t q = 0; q < kProbes.size(); ++q) {
      const auto &probe = probes[q];
      std::cout << tank.name << ',' << n * dt << ',' << dx << ',' << dt << ','
                << kProbes[q] << ',' << scale * probe.elevation_m - kDepth
                << ',' << scale * probe.discharge_m2s << ',' << rest_speed
                << ',' << std::sqrt(speed_sq) << ',' << energy << ','
                << bounds_pass << ',' << 0.0 << ',' << 0.0 << ','
                << wave_energy_scale << ','
                << initial_crest_volume / (kSpan * kProbeWidth) - kDepth << ','
                << energy - kinetic_energy << ',' << 1 << ','
                << geometry.wet_air_faces << ',' << geometry.fallback_faces
                << ',' << geometry.newly_wet << ',' << geometry.newly_dry
                << '\n';
    }
  }
}
}  // namespace

int main(int argc, char **argv) {
  try {
    const std::string_view level = argc >= 2 ? argv[1] : "coarse";
    const std::string_view transfer = argc >= 3 ? argv[2] : "apic";
    const std::string_view selected = argc >= 4 ? argv[3] : "all";
    if (argc > 4 ||
        (level != "coarse" && level != "half-step" && level != "fine") ||
        (transfer != "apic" && transfer != "pic") ||
        (selected != "all" &&
         std::ranges::none_of(
             kCases, [&](const Case &tank) { return tank.name == selected; })))
      throw std::invalid_argument(
          "Usage: flip_packet_study [coarse|half-step|fine [apic|pic "
          "[rest|reference|extended_reference|all]]]");
    const bool fine = level == "fine";
    const double dx = fine ? 0.25 : 0.5;
    const double dt = level == "coarse" ? 0.025 : 0.0125;
    std::cout
        << std::setprecision(12)
        << "case,time_s,dx_m,dt_s,probe_x_m,elevation_m,discharge_m2s,"
           "rest_speed_ms,peak_speed_ms,energy_per_density,bounds_pass,"
           "shelf_outlet_pressure_work_j,inlet_cell_pressure_work_j,"
           "initial_wave_energy_per_density,initial_crest_volume_height_m,"
           "marker_potential_per_density,pressure_geometry_available,"
           "wet_air_faces,inconsistent_phi_faces,newly_wet_cells,newly_dry_"
           "cells\n";
    for (const auto &tank : kCases)
      if (selected == tank.name || (selected == "all" && !tank.still_only))
        run(tank, dx, dt, transfer == "pic");
    return EXIT_SUCCESS;
  } catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return EXIT_FAILURE;
  }
}
