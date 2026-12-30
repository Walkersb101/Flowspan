#include "deposited_mass_projection.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <utility>

#include "pressure_cg.hpp"

namespace flip {
namespace {

struct CellEquation {
  std::array<int, 6> neighbor;
  std::array<double, 6> inverse_mass;
  double diagonal;
  double inverse_diagonal;
};

}  // namespace

// Empty faces have no particle contribution to the kinetic norm. Give
// those degrees of freedom a positive unit mass to complete the projection.
double projection_face_mass(float deposited_weight) {
  if (!std::isfinite(deposited_weight) || deposited_weight < 0)
    throw std::invalid_argument("Invalid deposited face mass");
  return deposited_weight > 0 ? deposited_weight : 1.;
}

// Fractional fluid distance theta in [ghost_fluid_theta_min, 1] across a
// wet-to-air face between a fluid cell (phi_fluid < 0) and an air neighbor
// (phi_air >= 0). Falls back to 1.0 when no signed distance field is present.
double ghost_fluid_theta(float phi_fluid, float phi_air) {
  if (!(phi_fluid < 0.0f && phi_air >= 0.0f)) return 1.0;
  const double denominator = double(phi_air) - double(phi_fluid);
  if (!(denominator > 0.0)) return 1.0;
  return std::clamp(-double(phi_fluid) / denominator, ghost_fluid_theta_min,
                    1.0);
}

bool project_deposited_mass(
    MacGrid &grid, float dt, int begin, int end, double reference_mass,
    bool warm_start, std::span<const BoundaryPressureBC> boundary_pressures,
    PressureDensity density, std::span<const PlicPlane> planes) {
  assert(dt > 0 && std::isfinite(dt));
  assert(begin >= 0 && begin < end && end <= grid.cells.nx);
  assert(reference_mass > 0 && std::isfinite(reference_mass));
  assert(planes.empty() || planes.size() == grid.cells.size());
  auto &[u, v, w] = grid.velocity;
  auto &pressure = grid.pressure;
  auto &divergence = grid.divergence;
  const auto &cells = grid.cells;
  const auto &weight = grid.weight;
  const auto &phi = grid.phi.values;
  const auto &volume_fraction = grid.volume_fraction.values;
  const auto &cell_types = grid.cell_types;
  const int nx = cells.nx, ny = cells.ny, nz = cells.nz, plane = nx * ny;
  const auto inverse_mass = [density](float deposited) {
    return density == PressureDensity::uniform
               ? 1.0
               : 1.0 / projection_face_mass(deposited);
  };
  const double h = cells.spacing;
  const auto divergence_at = [&](int i, int j, int k) {
    return ((double(u(i + 1, j, k)) - u(i, j, k)) +
            (double(v(i, j + 1, k)) - v(i, j, k)) +
            (double(w(i, j, k + 1)) - w(i, j, k))) /
           h;
  };
  std::vector<int> index(cells.size(), -1);
  std::vector<std::array<int, 3>> wet;
  wet.reserve(std::size_t(end - begin) * ny * nz);
  for (int k = 0; k < nz; ++k)
    for (int j = 0; j < ny; ++j)
      for (int i = begin; i < end; ++i) {
        const auto cell = (k * ny + j) * nx + i;
        if (cell_types[cell] == CellType::fluid) {
          index[cell] = static_cast<int>(wet.size());
          wet.push_back({i, j, k});
        }
      }

  const int sentinel = static_cast<int>(wet.size());
  // Map optional Dirichlet boundary pressures to (wet cell index, face 0..5).
  struct DirichletFace {
    bool active = false;
    double q_ext = 0.0;
    double distance_m = 0.0;
  };
  std::vector<std::array<DirichletFace, 6>> dirichlet;
  bool has_dirichlet_bc = false;
  if (!boundary_pressures.empty()) {
    dirichlet.resize(wet.size());
    const double q_scale = double(dt) * reference_mass / (double(h) * h);
    for (const auto &bc : boundary_pressures) {
      int ci = bc.i, cj = bc.j, ck = bc.k, face = -1;
      if (bc.axis == 0 && bc.i == begin) {
        face = 0;
      } else if (bc.axis == 0 && bc.i == end) {
        ci = end - 1;
        face = 1;
      } else if (bc.axis == 1 && bc.j == 0) {
        face = 2;
      } else if (bc.axis == 1 && bc.j == ny) {
        cj = ny - 1;
        face = 3;
      } else if (bc.axis == 2 && bc.k == 0) {
        face = 4;
      } else if (bc.axis == 2 && bc.k == nz) {
        ck = nz - 1;
        face = 5;
      }
      if (face < 0 || ci < begin || ci >= end || cj < 0 || cj >= ny || ck < 0 ||
          ck >= nz)
        continue;
      const int cell_idx = index[(ck * ny + cj) * nx + ci];
      if (cell_idx < 0) continue;
      const double distance =
          (bc.distance_m > 0.0f && std::isfinite(bc.distance_m))
              ? double(bc.distance_m)
              : h;
      dirichlet[cell_idx][face] = {true, double(bc.pressure) * q_scale,
                                   distance};
      has_dirichlet_bc = true;
    }
  }

  std::vector<CellEquation> equations;
  std::vector<double> rhs;
  equations.reserve(wet.size());
  rhs.reserve(wet.size());
  for (std::size_t cell_idx = 0; cell_idx < wet.size(); ++cell_idx) {
    const auto [i, j, k] = wet[cell_idx];
    const auto cell = (k * ny + j) * nx + i;
    const std::array offsets{-1, 1, -nx, nx, -plane, plane};
    const std::array face_weights{
        weight.u(i, j, k),     weight.u(i + 1, j, k), weight.v(i, j, k),
        weight.v(i, j + 1, k), weight.w(i, j, k),     weight.w(i, j, k + 1),
    };
    const std::array interior{i > begin,  i + 1 < end, j > 0,
                              j + 1 < ny, k > 0,       k + 1 < nz};
    std::array<double, 6> coefficients{};
    CellEquation equation;
    double rhs_value = -divergence_at(i, j, k);
    for (int face = 0; face < 6; ++face) {
      if (!interior[face]) {
        if (!dirichlet.empty() && dirichlet[cell_idx][face].active) {
          // Scale by h / distance_m so both the pressure stencil and velocity
          // gradient update use the exact center-to-sample distance.
          const double distance_scale =
              h / dirichlet[cell_idx][face].distance_m;
          const double face_mass =
              density == PressureDensity::uniform
                  ? 1.0
                  : std::max(double(face_weights[face]), reference_mass);
          coefficients[face] = distance_scale / face_mass;
          rhs_value += coefficients[face] * dirichlet[cell_idx][face].q_ext;
        }
        equation.neighbor[face] = sentinel;
        continue;
      }
      coefficients[face] = inverse_mass(face_weights[face]);
      const auto neighbor_cell = cell + offsets[face];
      const int neighbor = index[neighbor_cell];
      if (neighbor < 0) {
        constexpr double plic_theta_min = 0.2;
        const double theta =
            !planes.empty()
                ? plic_face_theta(planes[cell], volume_fraction[cell],
                                  planes[neighbor_cell],
                                  volume_fraction[neighbor_cell], face / 2,
                                  (face % 2 == 0) ? -1 : 1, plic_theta_min)
                : ghost_fluid_theta(phi[cell], phi[neighbor_cell]);
        coefficients[face] /= theta;
        equation.neighbor[face] = sentinel;
      } else {
        equation.neighbor[face] = neighbor;
      }
    }
    equation.inverse_mass = coefficients;
    equation.diagonal =
        std::accumulate(coefficients.begin(), coefficients.end(), 0.);
    equation.inverse_diagonal = 1.0 / equation.diagonal;
    equations.push_back(equation);
    rhs.push_back(rhs_value);
  }

  // With no internal solids, a connected wet component is unanchored only
  // when it fills the owned rectangle and has no Dirichlet boundary pressure.
  const bool sealed =
      !has_dirichlet_bc && wet.size() == std::size_t(end - begin) * ny * nz;
  if (sealed) {
    const double sum = std::accumulate(rhs.begin(), rhs.end(), 0.);
    double scale = 0;
    for (double value : rhs) scale += std::abs(value);
    // Prescribed boundary velocities are stored in float; allow rounding at
    // single-precision ULP scale even when interior divergence is near zero.
    double max_boundary_speed = 0;
    for (int k = 0; k < nz; ++k)
      for (int j = 0; j < ny; ++j)
        max_boundary_speed =
            std::max({max_boundary_speed, std::abs(double(u(begin, j, k))),
                      std::abs(double(u(end, j, k)))});
    const double tolerance =
        std::max({1e-7, 1e-7 * scale, 1e-6 * max_boundary_speed / h});
    if (std::abs(sum) > tolerance) return false;
  }
  const auto gauge = [&](std::vector<double> &values) {
    const double mean =
        std::accumulate(values.begin(), values.begin() + wet.size(), 0.) /
        wet.size();
    for (std::size_t cell = 0; cell < wet.size(); ++cell) values[cell] -= mean;
  };
  const auto multiply = [&](const auto &input, auto &out) {
    double dot = 0;
    for (std::size_t cell = 0; cell < wet.size(); ++cell) {
      const auto &row = equations[cell];
      // Air and wall neighbors point to the trailing zero sentinel in input.
      const double value = row.diagonal * input[cell] -
                           row.inverse_mass[0] * input[row.neighbor[0]] -
                           row.inverse_mass[1] * input[row.neighbor[1]] -
                           row.inverse_mass[2] * input[row.neighbor[2]] -
                           row.inverse_mass[3] * input[row.neighbor[3]] -
                           row.inverse_mass[4] * input[row.neighbor[4]] -
                           row.inverse_mass[5] * input[row.neighbor[5]];
      out[cell] = value;
      dot += input[cell] * value;
    }
    return dot;
  };
  const auto inverse_diagonal = [&](std::size_t cell) {
    return equations[cell].inverse_diagonal;
  };
  std::vector<double> q(wet.size());
  if (warm_start) {
    const double to_scaled = (dt * reference_mass) / (h * h);
    for (std::size_t cell = 0; cell < wet.size(); ++cell) {
      const auto [i, j, k] = wet[cell];
      q[cell] = double(pressure(i, j, k)) * to_scaled;
    }
  }
  if (!pressure_cg::solve(q, std::move(rhs), multiply, inverse_diagonal, sealed,
                          gauge, projection_tolerance,
                          projection_max_iterations, warm_start))
    return false;

  // The flux correction uses the same face mass as the pressure equation.
  // Wet cells write their negative faces and their positive wet/air faces.
  std::ranges::fill(pressure.values, 0.f);
  std::ranges::fill(divergence.values, 0.f);
  for (std::size_t cell = 0; cell < wet.size(); ++cell) {
    const auto [i, j, k] = wet[cell];
    const auto &row = equations[cell];
    const auto correction = [&](int face) {
      const int other = row.neighbor[face];
      const double q_other =
          other != sentinel
              ? q[other]
              : (!dirichlet.empty() && dirichlet[cell][face].active
                     ? dirichlet[cell][face].q_ext
                     : 0.);
      return static_cast<float>(h * row.inverse_mass[face] *
                                (q[cell] - q_other));
    };
    pressure(i, j, k) =
        static_cast<float>(q[cell] * h * h / (dt * reference_mass));
    const auto is_dirichlet = [&](int face) {
      return !dirichlet.empty() && dirichlet[cell][face].active;
    };
    if (i > begin || is_dirichlet(0)) u(i, j, k) -= correction(0);
    if (j > 0 || is_dirichlet(2)) v(i, j, k) -= correction(2);
    if (k > 0 || is_dirichlet(4)) w(i, j, k) -= correction(4);
    if ((i + 1 < end && row.neighbor[1] == sentinel) || is_dirichlet(1))
      u(i + 1, j, k) += correction(1);
    if ((j + 1 < ny && row.neighbor[3] == sentinel) || is_dirichlet(3))
      v(i, j + 1, k) += correction(3);
    if ((k + 1 < nz && row.neighbor[5] == sentinel) || is_dirichlet(5))
      w(i, j, k + 1) += correction(5);
  }
  for (const auto [i, j, k] : wet)
    divergence(i, j, k) = static_cast<float>(divergence_at(i, j, k));
  return true;
}

void MacGrid::project(float dt, TransferMode transfer) {
  if (!(dt > 0 && std::isfinite(dt)))
    throw std::invalid_argument("Time step must be finite and positive");
  enforce_walls();
  const auto density = pressure_density(transfer);
  const double reference_mass = [&] {
    if (density == PressureDensity::uniform) return 1.0;
    // Deposited weight in marker-mass units per occupied cell.
    const auto wet = std::ranges::count(cell_types, CellType::fluid);
    const double deposited =
        std::accumulate(weight.u.values.begin(), weight.u.values.end(), 0.);
    return deposited > 0 && wet ? deposited / wet : 1.;
  }();
  if (!project_deposited_mass(*this, dt, 0, cells.nx, reference_mass, false, {},
                              density))
    throw std::runtime_error("Pressure projection did not converge");
}

}  // namespace flip
