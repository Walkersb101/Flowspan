#include "lbm/solver.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "collision_internal.hpp"

namespace lbm {

LbmSolver::LbmSolver(sim::Lattice3D lattice, LbmUnits units)
    : lattice_(lattice),
      units_(units),
      states_(lattice_.size(), CellState::fluid),
      f_(d3q19_directions * lattice_.size(), 0.0),
      f_next_(d3q19_directions * lattice_.size(), 0.0),
      rho_(lattice_.size(), 1.0),
      ux_(lattice_.size(), 0.0),
      uy_(lattice_.size(), 0.0),
      uz_(lattice_.size(), 0.0),
      wall_ux_(lattice_.size(), 0.0),
      wall_uy_(lattice_.size(), 0.0),
      wall_uz_(lattice_.size(), 0.0) {
  detail::validate_units(units_);
  if (!(std::abs(units_.dx_m - double(lattice_.spacing)) <=
        detail::spacing_match_tolerance * std::max(1.0, units_.dx_m))) {
    throw std::invalid_argument(
        "LBM lattice spacing must match LbmUnits::dx_m");
  }
  omega_plus_ = 1.0 / units_.tau_plus();
  omega_minus_ = 1.0 / units_.tau_minus();
  reset();
}

void LbmSolver::reset(double rho_lb, std::array<double, 3> u_ms) {
  if (!std::isfinite(rho_lb) || rho_lb <= 0.0)
    throw std::invalid_argument("Initial lattice density must be positive");
  const auto u_lb = units_.to_lattice_velocity(u_ms);
  const std::size_t n = lattice_.size();
  for (std::size_t idx = 0; idx < n; ++idx) {
    rho_[idx] = rho_lb;
    ux_[idx] = u_lb[0];
    uy_[idx] = u_lb[1];
    uz_[idx] = u_lb[2];
    for (std::size_t q = 0; q < d3q19_directions; ++q) {
      f_[q * n + idx] = d3q19_equilibrium(q, rho_lb, u_lb);
    }
  }
}

void LbmSolver::set_solid(int i, int j, int k,
                          std::array<double, 3> wall_velocity_ms) {
  const auto idx = lattice_.index(i, j, k);
  const auto u_lb = units_.to_lattice_velocity(wall_velocity_ms);
  states_[idx] = CellState::solid;
  wall_ux_[idx] = u_lb[0];
  wall_uy_[idx] = u_lb[1];
  wall_uz_[idx] = u_lb[2];
  ux_[idx] = u_lb[0];
  uy_[idx] = u_lb[1];
  uz_[idx] = u_lb[2];
}

void LbmSolver::set_fluid(int i, int j, int k) {
  const auto idx = lattice_.index(i, j, k);
  states_[idx] = CellState::fluid;
  wall_ux_[idx] = wall_uy_[idx] = wall_uz_[idx] = 0.0;
}

void LbmSolver::refill_fluid_cell(int i, int j, int k,
                                  std::array<double, 3> fallback_velocity_ms) {
  const auto idx = lattice_.index(i, j, k);
  if (states_[idx] == CellState::fluid) return;
  const int nx = lattice_.nx, ny = lattice_.ny, nz = lattice_.nz;
  double rho_sum = 0.0;
  std::array<double, 3> u_sum{0.0, 0.0, 0.0};
  int count = 0;
  for (std::size_t q = 1; q < d3q19_directions; ++q) {
    const int ni = detail::wrap_index(i + d3q19_c[q][0], nx);
    const int nj = detail::wrap_index(j + d3q19_c[q][1], ny);
    const int nk = detail::wrap_index(k + d3q19_c[q][2], nz);
    const auto n_idx = lattice_.index(ni, nj, nk);
    if (states_[n_idx] != CellState::fluid) continue;
    rho_sum += rho_[n_idx];
    u_sum[0] += ux_[n_idx];
    u_sum[1] += uy_[n_idx];
    u_sum[2] += uz_[n_idx];
    ++count;
  }
  const double rho_init = count > 0 ? rho_sum / double(count) : 1.0;
  const std::array<double, 3> u_init =
      count > 0 ? std::array<double, 3>{u_sum[0] / double(count),
                                        u_sum[1] / double(count),
                                        u_sum[2] / double(count)}
                : units_.to_lattice_velocity(fallback_velocity_ms);
  states_[idx] = CellState::fluid;
  wall_ux_[idx] = wall_uy_[idx] = wall_uz_[idx] = 0.0;
  rho_[idx] = rho_init;
  ux_[idx] = u_init[0];
  uy_[idx] = u_init[1];
  uz_[idx] = u_init[2];
  const std::size_t n = lattice_.size();
  for (std::size_t q = 0; q < d3q19_directions; ++q)
    f_[q * n + idx] = d3q19_equilibrium(q, rho_init, u_init);
}

void LbmSolver::set_cell_accel(int i, int j, int k,
                               std::array<double, 3> accel_ms2) {
  if (!has_cell_accels_) {
    const std::size_t n = lattice_.size();
    cell_ax_.assign(n, 0.0);
    cell_ay_.assign(n, 0.0);
    cell_az_.assign(n, 0.0);
    has_cell_accels_ = true;
  }
  const auto idx = lattice_.index(i, j, k);
  cell_ax_[idx] = accel_ms2[0];
  cell_ay_[idx] = accel_ms2[1];
  cell_az_[idx] = accel_ms2[2];
}

void LbmSolver::clear_cell_accels() {
  if (!has_cell_accels_) return;
  std::fill(cell_ax_.begin(), cell_ax_.end(), 0.0);
  std::fill(cell_ay_.begin(), cell_ay_.end(), 0.0);
  std::fill(cell_az_.begin(), cell_az_.end(), 0.0);
  has_cell_accels_ = false;
}

void LbmSolver::step(std::array<double, 3> body_accel_ms2) {
  const int nx = lattice_.nx;
  const int ny = lattice_.ny;
  const int nz = lattice_.nz;
  const std::size_t n = lattice_.size();
  const auto g_lb = units_.to_lattice_accel(body_accel_ms2);
  const double accel_scale = units_.dt_s * units_.dt_s / units_.dx_m;
  const bool global_force =
      (g_lb[0] != 0.0 || g_lb[1] != 0.0 || g_lb[2] != 0.0);
  const bool use_cell_accels = has_cell_accels_;

  // 1. Macroscopic moments + TRT collision + Guo forcing + push streaming
  //    (with halfway stationary/moving-wall bounce-back).
  bool nonpositive_density = false;
#pragma omp parallel for collapse( \
        2) if (n >= detail::parallel_lbm_cell_threshold)
  for (int k = 0; k < nz; ++k) {
    for (int j = 0; j < ny; ++j) {
      for (int i = 0; i < nx; ++i) {
        const std::size_t idx = lattice_.index(i, j, k);
        if (states_[idx] == CellState::solid) continue;

        std::array<double, d3q19_directions> f_loc{};
        double rho = 0.0;
        double mx = 0.0, my = 0.0, mz = 0.0;
        for (std::size_t q = 0; q < d3q19_directions; ++q) {
          const double fq = f_[q * n + idx];
          f_loc[q] = fq;
          rho += fq;
          mx += d3q19_c[q][0] * fq;
          my += d3q19_c[q][1] * fq;
          mz += d3q19_c[q][2] * fq;
        }
        if (!(rho > 0.0)) {
#pragma omp atomic write
          nonpositive_density = true;
          continue;
        }
        const double inv_rho = 1.0 / rho;
        double ax_lb = g_lb[0];
        double ay_lb = g_lb[1];
        double az_lb = g_lb[2];
        if (use_cell_accels) {
          ax_lb += cell_ax_[idx] * accel_scale;
          ay_lb += cell_ay_[idx] * accel_scale;
          az_lb += cell_az_[idx] * accel_scale;
        }
        const bool cell_has_force =
            global_force ||
            (use_cell_accels && (cell_ax_[idx] != 0.0 || cell_ay_[idx] != 0.0 ||
                                 cell_az_[idx] != 0.0));
        const std::array<double, 3> force{rho * ax_lb, rho * ay_lb,
                                          rho * az_lb};
        const std::array<double, 3> u{
            (mx + detail::half * force[0]) * inv_rho,
            (my + detail::half * force[1]) * inv_rho,
            (mz + detail::half * force[2]) * inv_rho,
        };
        rho_[idx] = rho;
        ux_[idx] = u[0];
        uy_[idx] = u[1];
        uz_[idx] = u[2];

        const auto f_post =
            detail::collide_trt_cell(f_loc, rho, u, force, cell_has_force,
                                     units_, omega_plus_, omega_minus_);

        for (std::size_t q = 0; q < d3q19_directions; ++q) {
          const int ni = detail::wrap_index(i + d3q19_c[q][0], nx);
          const int nj = detail::wrap_index(j + d3q19_c[q][1], ny);
          const int nk = detail::wrap_index(k + d3q19_c[q][2], nz);
          const std::size_t n_idx = lattice_.index(ni, nj, nk);
          if (states_[n_idx] == CellState::solid) {
            // Halfway bounce-back with optional moving-wall momentum injection.
            const std::size_t q_opp = d3q19_opposite[q];
            const double c_dot_uw = d3q19_c[q][0] * wall_ux_[n_idx] +
                                    d3q19_c[q][1] * wall_uy_[n_idx] +
                                    d3q19_c[q][2] * wall_uz_[n_idx];
            f_next_[q_opp * n + idx] =
                f_post[q] - detail::moving_wall_factor * d3q19_w[q] * rho *
                                inv_cs_squared * c_dot_uw;
          } else {
            f_next_[q * n + n_idx] = f_post[q];
          }
        }
      }
    }
  }

  if (nonpositive_density)
    throw std::runtime_error("Nonpositive lattice density in LbmSolver::step");

  f_.swap(f_next_);

  // 2. Refresh macroscopic fields after streaming so queries reflect t + dt.
  for (std::size_t idx = 0; idx < n; ++idx) {
    if (states_[idx] == CellState::solid) continue;
    double rho = 0.0, mx = 0.0, my = 0.0, mz = 0.0;
    for (std::size_t q = 0; q < d3q19_directions; ++q) {
      const double fq = f_[q * n + idx];
      rho += fq;
      mx += d3q19_c[q][0] * fq;
      my += d3q19_c[q][1] * fq;
      mz += d3q19_c[q][2] * fq;
    }
    if (!(rho > 0.0))
      throw std::runtime_error(
          "Nonpositive lattice density in LbmSolver::step");
    const double inv_rho = 1.0 / rho;
    double ax_lb = g_lb[0];
    double ay_lb = g_lb[1];
    double az_lb = g_lb[2];
    if (use_cell_accels) {
      ax_lb += cell_ax_[idx] * accel_scale;
      ay_lb += cell_ay_[idx] * accel_scale;
      az_lb += cell_az_[idx] * accel_scale;
    }
    rho_[idx] = rho;
    ux_[idx] = (mx + detail::half * rho * ax_lb) * inv_rho;
    uy_[idx] = (my + detail::half * rho * ay_lb) * inv_rho;
    uz_[idx] = (mz + detail::half * rho * az_lb) * inv_rho;
  }
}

std::array<double, d3q19_directions> LbmSolver::populations(int i, int j,
                                                            int k) const {
  const std::size_t idx = lattice_.index(i, j, k);
  const std::size_t n = lattice_.size();
  std::array<double, d3q19_directions> f_loc{};
  for (std::size_t q = 0; q < d3q19_directions; ++q) {
    f_loc[q] = f_[q * n + idx];
  }
  return f_loc;
}

void LbmSolver::set_populations(
    int i, int j, int k, const std::array<double, d3q19_directions> &f_loc,
    double rho_lb, std::array<double, 3> u_lb) {
  const std::size_t idx = lattice_.index(i, j, k);
  const std::size_t n = lattice_.size();
  for (std::size_t q = 0; q < d3q19_directions; ++q) {
    f_[q * n + idx] = f_loc[q];
  }
  rho_[idx] = rho_lb;
  ux_[idx] = u_lb[0];
  uy_[idx] = u_lb[1];
  uz_[idx] = u_lb[2];
}

LbmDiagnostics LbmSolver::diagnostics() const {
  LbmDiagnostics diag;
  const std::size_t n = lattice_.size();
  for (std::size_t idx = 0; idx < n; ++idx) {
    if (states_[idx] == CellState::solid) continue;
    ++diag.fluid_cells;
    const double rho = rho_[idx];
    diag.total_mass_lb += rho;
    const double u2 =
        ux_[idx] * ux_[idx] + uy_[idx] * uy_[idx] + uz_[idx] * uz_[idx];
    if (rho > 0.0) diag.kinetic_energy_lb += detail::half * rho * u2;
    diag.max_speed_lb = std::max(diag.max_speed_lb, std::sqrt(u2));
  }
  diag.max_speed_ms = diag.max_speed_lb * units_.velocity_scale_ms();
  return diag;
}

void LbmSolver::rescale_dt(double new_dt_s) {
  constexpr double kMinSafeTauPlus = 0.505;
  if (!std::isfinite(new_dt_s) || !(new_dt_s > 0.0))
    throw std::invalid_argument("LbmSolver::rescale_dt requires positive dt_s");

  LbmUnits next_units = units_;
  next_units.dt_s = new_dt_s;
  detail::validate_units(next_units);
  const double tau_old = units_.tau_plus();
  const double tau_new = next_units.tau_plus();
  if (!(tau_new > kMinSafeTauPlus)) {
    throw std::invalid_argument(
        "LbmSolver::rescale_dt would push tau_plus below stability floor");
  }

  const double dt_ratio = new_dt_s / units_.dt_s;
  // Non-equilibrium stress scales as f_neq ~ tau_plus * dt * S, so preserving
  // the physical strain-rate tensor S requires scaling f_neq by
  // (tau_new * dt_new) / (tau_old * dt_old).
  const double neq_scale = (tau_new / tau_old) * dt_ratio;
  const std::size_t n = lattice_.size();

#pragma omp parallel for if (n >= detail::parallel_lbm_cell_threshold)
  for (std::size_t idx = 0; idx < n; ++idx) {
    if (states_[idx] == CellState::solid) {
      wall_ux_[idx] *= dt_ratio;
      wall_uy_[idx] *= dt_ratio;
      wall_uz_[idx] *= dt_ratio;
      ux_[idx] *= dt_ratio;
      uy_[idx] *= dt_ratio;
      uz_[idx] *= dt_ratio;
      continue;
    }

    // Recompute the bare population moment directly from f_ (without any
    // cached Guo F/(2*rho) half-step shift) so f_neq has zero first moment
    // and rescaling preserves exact momentum in forced flows.
    double rho = 0.0;
    double mx = 0.0, my = 0.0, mz = 0.0;
    for (std::size_t q = 0; q < d3q19_directions; ++q) {
      const double fq = f_[q * n + idx];
      rho += fq;
      mx += fq * d3q19_c[q][0];
      my += fq * d3q19_c[q][1];
      mz += fq * d3q19_c[q][2];
    }
    const double inv_rho = rho > 0.0 ? 1.0 / rho : 0.0;
    const std::array<double, 3> u_bare_old{mx * inv_rho, my * inv_rho,
                                           mz * inv_rho};
    const std::array<double, 3> u_bare_new{u_bare_old[0] * dt_ratio,
                                           u_bare_old[1] * dt_ratio,
                                           u_bare_old[2] * dt_ratio};

    std::array<double, d3q19_directions> f_new{};
    std::array<double, d3q19_directions> feq_new{};
    bool any_negative = false;
    for (std::size_t q = 0; q < d3q19_directions; ++q) {
      const double f_old = f_[q * n + idx];
      const double feq_old = d3q19_equilibrium(q, rho, u_bare_old);
      feq_new[q] = d3q19_equilibrium(q, rho, u_bare_new);
      f_new[q] = feq_new[q] + neq_scale * (f_old - feq_old);
      if (f_new[q] < 0.0) any_negative = true;
    }

    if (any_negative) {
      double alpha = 1.0;
      for (std::size_t q = 0; q < d3q19_directions; ++q) {
        if (f_new[q] < 0.0 && feq_new[q] >= 0.0) {
          const double denom = feq_new[q] - f_new[q];
          if (denom > 0.0) alpha = std::min(alpha, feq_new[q] / denom);
        }
      }
      alpha = std::clamp(alpha, 0.0, 1.0);
      for (std::size_t q = 0; q < d3q19_directions; ++q) {
        f_new[q] = feq_new[q] + alpha * (f_new[q] - feq_new[q]);
      }
    }

    for (std::size_t q = 0; q < d3q19_directions; ++q)
      f_[q * n + idx] = f_new[q];
    rho_[idx] = rho;
    ux_[idx] *= dt_ratio;
    uy_[idx] *= dt_ratio;
    uz_[idx] *= dt_ratio;
  }

  units_ = next_units;
  omega_plus_ = 1.0 / units_.tau_plus();
  omega_minus_ = 1.0 / units_.tau_minus();
}

}  // namespace lbm
