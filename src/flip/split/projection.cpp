#include "projection.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <numeric>
#include <stdexcept>

#include "../deposited_mass_projection.hpp"
#include "flip/split.hpp"

namespace flip::split_detail {

using sim::sync::Stage;
using sim::sync::StepExchange;

namespace {

double cell_divergence(const sim::StaggeredFaces &velocity, int i, int j,
                       int k) {
  return ((double(velocity.u(i + 1, j, k)) - velocity.u(i, j, k)) +
          (double(velocity.v(i, j + 1, k)) - velocity.v(i, j, k)) +
          (double(velocity.w(i, j, k + 1)) - velocity.w(i, j, k))) /
         double(velocity.u.lattice.spacing);
}

void require_finite(double value, const char *message) {
  if (!std::isfinite(value)) throw std::runtime_error(message);
}

}  // namespace

LocalProjection::LocalProjection(MacGrid &grid, bool left,
                                 TransferMode transfer,
                                 std::span<const PlicPlane> planes)
    : grid(grid),
      left_side(left),
      transfer_mode(transfer),
      plic_planes(planes),
      n(grid.cells.ny),
      half(n / 2),
      h(grid.cells.spacing),
      begin(left ? 0 : halo),
      end(begin + half),
      seam_cell(left ? end - 1 : begin),
      ghost_cell(left ? end : begin - 1),
      seam_face(left ? end : begin),
      seam_local_index(std::size_t(n) * n, -1),
      seam_ghost_index(std::size_t(n) * n, -1) {
  const auto &cells = grid.cells;
  const auto &weight = grid.weight;
  const auto &phi = grid.phi.values;
  const auto &volume_fraction = grid.volume_fraction.values;
  const auto &cell_types = grid.cell_types;
  const int nx = cells.nx, ny = cells.ny, nz = cells.nz, plane = nx * ny;
  const auto density = pressure_density(transfer_mode);
  const auto inverse_mass = [density](float deposited) {
    return density == PressureDensity::uniform
               ? 1.0
               : 1.0 / projection_face_mass(deposited);
  };

  std::vector<int> index(cells.size(), -1);
  wet.reserve(std::size_t(half) * ny * nz);
  for (int k = 0; k < nz; ++k)
    for (int j = 0; j < ny; ++j)
      for (int i = begin; i < end; ++i) {
        const auto cell = (k * ny + j) * nx + i;
        if (cell_types[cell] == CellType::fluid) {
          index[cell] = static_cast<int>(wet.size());
          wet.push_back({i, j, k});
        }
      }

  for (int k = 0; k < nz; ++k)
    for (int j = 0; j < ny; ++j) {
      const int flat = k * ny + j;
      const int local = index[(k * ny + j) * nx + seam_cell];
      if (local >= 0) {
        seam_local_index[flat] = local;
        owned_seam.push_back(local);
      }
      const int ghost_cell_idx = (k * ny + j) * nx + ghost_cell;
      if (cell_types[ghost_cell_idx] == CellType::fluid) {
        const int ghost_slot = static_cast<int>(wet.size() + ghost_seam.size());
        index[ghost_cell_idx] = ghost_slot;
        seam_ghost_index[flat] = ghost_slot;
        ghost_seam.push_back(ghost_slot);
      }
    }

  sentinel = static_cast<int>(wet.size() + ghost_seam.size());
  equations.reserve(wet.size());
  rhs.reserve(wet.size());
  for (const auto [i, j, k] : wet) {
    const auto cell = (k * ny + j) * nx + i;
    const int global_i = left_side ? i : i - halo + half;
    const std::array offsets{-1, 1, -nx, nx, -plane, plane};
    std::array coefficients{
        global_i > 0 ? inverse_mass(weight.u(i, j, k)) : 0.,
        global_i + 1 < n ? inverse_mass(weight.u(i + 1, j, k)) : 0.,
        j > 0 ? inverse_mass(weight.v(i, j, k)) : 0.,
        j + 1 < ny ? inverse_mass(weight.v(i, j + 1, k)) : 0.,
        k > 0 ? inverse_mass(weight.w(i, j, k)) : 0.,
        k + 1 < nz ? inverse_mass(weight.w(i, j, k + 1)) : 0.,
    };
    CellEquation equation;
    for (int face = 0; face < 6; ++face) {
      if (coefficients[face] == 0.) {
        equation.neighbor[face] = sentinel;
        continue;
      }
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
    rhs.push_back(-cell_divergence(grid.velocity, i, j, k));
  }
}

double LocalProjection::combine(double local, double peer) const {
  return left_side ? local + peer : peer + local;
}

void LocalProjection::exchange_seam(std::vector<double> &values,
                                    StepExchange &exchange) {
  outgoing.resize(owned_seam.size());
  for (std::size_t i = 0; i < owned_seam.size(); ++i)
    outgoing[i] = values[owned_seam[i]];
  exchange.swap(Stage::pressure, std::span<const double>{outgoing}, incoming,
                ghost_seam.size());
  for (std::size_t i = 0; i < ghost_seam.size(); ++i) {
    require_finite(incoming[i], "Nonfinite split pressure halo value");
    values[ghost_seam[i]] = incoming[i];
  }
}

ProjectionResult LocalProjection::solve(float dt, StepExchange &exchange) {
  const std::size_t count = wet.size();
  double local_rhs_sum = 0, local_rhs_abs = 0, local_max_residual = 0;
  for (double value : rhs) {
    require_finite(value, "Nonfinite split pressure source");
    local_rhs_sum += value;
    local_rhs_abs += std::abs(value);
    local_max_residual = std::max(local_max_residual, std::abs(value));
  }
  double local_deposited = 0;
  const int u_begin = left_side ? begin : begin + 1;
  const int u_end = end + 1;
  for (int k = 0; k < n; ++k)
    for (int j = 0; j < n; ++j)
      for (int i = u_begin; i < u_end; ++i)
        local_deposited += grid.weight.u(i, j, k);
  const std::array convergence_packet{double(count), local_rhs_sum,
                                      local_rhs_abs, local_max_residual,
                                      local_deposited};
  static_assert(convergence_packet.size() <= split_convergence_doubles);
  const auto [peer_count_d, peer_rhs_sum, peer_rhs_abs, peer_max_residual,
              peer_deposited] =
      exchange.swap(Stage::convergence, convergence_packet);
  require_finite(peer_count_d, "Nonfinite split pressure source");
  require_finite(peer_rhs_sum, "Nonfinite split pressure source");
  require_finite(peer_rhs_abs, "Nonfinite split pressure source");
  require_finite(peer_max_residual, "Nonfinite split pressure source");
  require_finite(peer_deposited, "Nonfinite split pressure source");

  const std::size_t total_wet = count + static_cast<std::size_t>(peer_count_d);
  const double total_deposited = combine(local_deposited, peer_deposited);
  const double reference_mass =
      pressure_density(transfer_mode) == PressureDensity::uniform
          ? 1.0
          : (total_deposited > 0.0 && total_wet > 0
                 ? total_deposited / double(total_wet)
                 : 1.0);
  const bool sealed = total_wet == std::size_t(n) * n * n;

  std::vector<double> q(sentinel + 1, 0.0);
  ProjectionResult result;

  if (sealed) {
    const double sum = combine(local_rhs_sum, peer_rhs_sum);
    const double scale = combine(local_rhs_abs, peer_rhs_abs);
    const double flux_tolerance = std::max(1e-7, 1e-7 * scale);
    if (std::abs(sum) > flux_tolerance)
      throw std::runtime_error(
          "Deposited-mass pressure projection did not converge");
    const double mean = sum / double(total_wet);
    for (double &value : rhs) value -= mean;
  }

  auto residual = std::move(rhs);
  std::vector<double> direction(sentinel + 1, 0.0);
  std::vector<double> product(count, 0.0);
  std::vector<double> preconditioned(count, 0.0);

  double residual_dot = 0;
  bool converged = false;
  if (!sealed) {
    if (std::max(local_max_residual, peer_max_residual) <= projection_tolerance)
      converged = true;
    else {
      double local_dot = 0;
      for (std::size_t c = 0; c < count; ++c) {
        const double z = residual[c] * equations[c].inverse_diagonal;
        direction[c] = z;
        local_dot += residual[c] * z;
      }
      const double peer_dot =
          exchange.swap(Stage::convergence, std::array{local_dot})[0];
      require_finite(peer_dot, "Nonfinite split pressure residual");
      residual_dot = combine(local_dot, peer_dot);
    }
  } else {
    local_max_residual = 0;
    double local_dir_sum = 0;
    for (std::size_t c = 0; c < count; ++c) {
      local_max_residual = std::max(local_max_residual, std::abs(residual[c]));
      const double z = residual[c] * equations[c].inverse_diagonal;
      direction[c] = z;
      local_dir_sum += z;
    }
    const auto [peer_max, peer_dir_sum] = exchange.swap(
        Stage::convergence, std::array{local_max_residual, local_dir_sum});
    require_finite(peer_max, "Nonfinite split pressure residual");
    require_finite(peer_dir_sum, "Nonfinite split pressure residual");
    if (std::max(local_max_residual, peer_max) <= projection_tolerance) {
      converged = true;
    } else {
      const double dir_mean =
          combine(local_dir_sum, peer_dir_sum) / double(total_wet);
      double local_dot = 0;
      for (std::size_t c = 0; c < count; ++c) {
        direction[c] -= dir_mean;
        local_dot += residual[c] * direction[c];
      }
      const double peer_dot =
          exchange.swap(Stage::convergence, std::array{local_dot})[0];
      require_finite(peer_dot, "Nonfinite split pressure residual");
      residual_dot = combine(local_dot, peer_dot);
    }
  }

  for (int iteration = 0; !converged && iteration < projection_max_iterations;
       ++iteration) {
    exchange_seam(direction, exchange);
    ++result.exchanges;

    double local_denom = 0;
    for (std::size_t c = 0; c < count; ++c) {
      const auto &row = equations[c];
      const double value = row.diagonal * direction[c] -
                           row.inverse_mass[0] * direction[row.neighbor[0]] -
                           row.inverse_mass[1] * direction[row.neighbor[1]] -
                           row.inverse_mass[2] * direction[row.neighbor[2]] -
                           row.inverse_mass[3] * direction[row.neighbor[3]] -
                           row.inverse_mass[4] * direction[row.neighbor[4]] -
                           row.inverse_mass[5] * direction[row.neighbor[5]];
      product[c] = value;
      local_denom += direction[c] * value;
    }
    const double peer_denom =
        exchange.swap(Stage::convergence, std::array{local_denom})[0];
    require_finite(peer_denom, "Nonfinite split pressure residual");
    const double denominator = combine(local_denom, peer_denom);
    if (!(denominator > 0) || !std::isfinite(denominator))
      throw std::runtime_error(
          "Deposited-mass pressure projection did not converge");

    const double alpha = residual_dot / denominator;
    double local_max = 0, local_next = 0, local_z_sum = 0;
    for (std::size_t c = 0; c < count; ++c) {
      q[c] += alpha * direction[c];
      const double r = residual[c] - alpha * product[c];
      residual[c] = r;
      local_max = std::max(local_max, std::abs(r));
      const double z = r * equations[c].inverse_diagonal;
      preconditioned[c] = z;
      local_next += r * z;
      local_z_sum += z;
    }

    double next_dot = 0;
    if (!sealed) {
      const auto [peer_max, peer_next] =
          exchange.swap(Stage::convergence, std::array{local_max, local_next});
      require_finite(peer_max, "Nonfinite split pressure residual");
      require_finite(peer_next, "Nonfinite split pressure residual");
      if (std::max(local_max, peer_max) <= projection_tolerance) {
        converged = true;
        break;
      }
      next_dot = combine(local_next, peer_next);
    } else {
      const auto [peer_max, peer_z_sum] =
          exchange.swap(Stage::convergence, std::array{local_max, local_z_sum});
      require_finite(peer_max, "Nonfinite split pressure residual");
      require_finite(peer_z_sum, "Nonfinite split pressure residual");
      if (std::max(local_max, peer_max) <= projection_tolerance) {
        const double local_q_sum =
            std::accumulate(q.begin(), q.begin() + count, 0.);
        const double peer_q_sum =
            exchange.swap(Stage::convergence, std::array{local_q_sum})[0];
        require_finite(peer_q_sum, "Nonfinite split pressure residual");
        const double q_mean =
            combine(local_q_sum, peer_q_sum) / double(total_wet);
        for (std::size_t c = 0; c < count; ++c) q[c] -= q_mean;
        converged = true;
        break;
      }
      const double z_mean =
          combine(local_z_sum, peer_z_sum) / double(total_wet);
      double local_dot = 0;
      for (std::size_t c = 0; c < count; ++c) {
        preconditioned[c] -= z_mean;
        local_dot += residual[c] * preconditioned[c];
      }
      const double peer_dot =
          exchange.swap(Stage::convergence, std::array{local_dot})[0];
      require_finite(peer_dot, "Nonfinite split pressure residual");
      next_dot = combine(local_dot, peer_dot);
    }

    if (!(residual_dot > 0.0) || !std::isfinite(residual_dot))
      throw std::runtime_error(
          "Deposited-mass pressure projection did not converge");
    const double beta = next_dot / residual_dot;
    for (std::size_t c = 0; c < count; ++c)
      direction[c] = preconditioned[c] + beta * direction[c];
    residual_dot = next_dot;
  }

  if (!converged)
    throw std::runtime_error(
        "Deposited-mass pressure projection did not converge");

  if (result.exchanges > 0) {
    exchange_seam(q, exchange);
    ++result.exchanges;
    apply_velocity_correction(q);
  }

  if (left_side) {
    for (int k = 0; k < n; ++k)
      for (int j = 0; j < n; ++j) {
        const int flat = k * n + j;
        const int local = seam_local_index[flat];
        const int remote = seam_ghost_index[flat];
        if (local >= 0 || remote >= 0)
          result.volume +=
              grid.velocity.u(seam_face, j, k) * double(dt) * h * h;
        if (local >= 0 && remote >= 0)
          result.impulse +=
              0.5 * (q[local] + q[remote]) * h * h * h * h / reference_mass;
      }
  }
  return result;
}

void LocalProjection::apply_velocity_correction(const std::vector<double> &q) {
  auto &[u, v, w] = grid.velocity;
  const auto &weight = grid.weight;
  const auto density = pressure_density(transfer_mode);
  const auto inverse_mass = [density](float deposited) {
    return density == PressureDensity::uniform
               ? 1.0
               : 1.0 / projection_face_mass(deposited);
  };
  for (std::size_t c = 0; c < wet.size(); ++c) {
    const auto [i, j, k] = wet[c];
    const auto &row = equations[c];
    const auto correction = [&](int face) {
      return static_cast<float>(h * row.inverse_mass[face] *
                                (q[c] - q[row.neighbor[face]]));
    };
    const int global_i = left_side ? i : i - halo + half;
    if (global_i > 0) u(i, j, k) -= correction(0);
    if (j > 0) v(i, j, k) -= correction(2);
    if (k > 0) w(i, j, k) -= correction(4);
    if (global_i + 1 < n && row.neighbor[1] == sentinel)
      u(i + 1, j, k) += correction(1);
    if (j + 1 < n && row.neighbor[3] == sentinel)
      v(i, j + 1, k) += correction(3);
    if (k + 1 < n && row.neighbor[5] == sentinel)
      w(i, j, k + 1) += correction(5);
  }

  // At a wet right seam cell, its negative face belongs to the left rank.
  // Use the exact same correction that cell applies in the unsplit tank.
  if (left_side) {
    for (int k = 0; k < n; ++k)
      for (int j = 0; j < n; ++j) {
        const int flat = k * n + j;
        const int remote = seam_ghost_index[flat];
        if (remote < 0) continue;
        const int local = seam_local_index[flat];
        const double q_left = local >= 0 ? q[local] : 0.0;
        double inv_m = inverse_mass(weight.u(seam_face, j, k));
        if (local < 0) {
          const auto remote_cell = grid.pressure.index(ghost_cell, j, k);
          const auto local_cell = grid.pressure.index(seam_cell, j, k);
          constexpr double plic_theta_min = 0.2;
          const double theta =
              !plic_planes.empty()
                  ? plic_face_theta(plic_planes[remote_cell],
                                    grid.volume_fraction.values[remote_cell],
                                    plic_planes[local_cell],
                                    grid.volume_fraction.values[local_cell], 0,
                                    -1, plic_theta_min)
                  : ghost_fluid_theta(grid.phi.values[remote_cell],
                                      grid.phi.values[local_cell]);
          inv_m /= theta;
        }
        u(seam_face, j, k) -=
            static_cast<float>(h * inv_m * (q[remote] - q_left));
      }
  }
}

double LocalProjection::max_divergence() const {
  double maximum = 0;
  for (const auto [i, j, k] : wet) {
    const double div = cell_divergence(grid.velocity, i, j, k);
    maximum = std::isfinite(div) ? std::max(maximum, std::abs(div))
                                 : std::numeric_limits<double>::infinity();
  }
  return maximum;
}

}  // namespace flip::split_detail
