#include "lbm/solver.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace lbm {
namespace {

inline constexpr double min_relaxation_time = 0.5;
inline constexpr double half = 0.5;
inline constexpr double moving_wall_factor = 2.0;
// Smagorinsky closure constant: 4 * (1/cs^2)^2 * (1/2) = 18 in
// tau_eff = (tau_0 + sqrt(tau_0^2 + 18 C_s^2 Q / rho)) / 2.
inline constexpr double smagorinsky_closure_factor = 18.0;
inline constexpr double two = 2.0;

// Effective symmetric relaxation time with Smagorinsky eddy viscosity
// (lattice units, dx_lb = dt_lb = 1).
//
// Non-equilibrium momentum flux  Pi_ab = sum_q (f_q - f_q^eq) c_qa c_qb
//   Pi_ab = -2 rho cs^2 tau_eff S_ab,   S_ab = (d_a u_b + d_b u_a) / 2.
// Strain magnitude |S| = sqrt(2 S_ab S_ab) = sqrt(2 Pi:Pi) / (2 rho cs^2
// tau_eff). Eddy viscosity nu_t = (C_s dx_lb)^2 |S| and
// tau_eff = 1/2 + 3 (nu_lb + nu_t) = tau_0 + 3 nu_t. Since Pi depends on
// tau_eff, substitution gives tau_eff^2 - tau_0 tau_eff - 4.5 C_s^2 Q / rho = 0
// whose positive root is closed-form (Hou et al. 1996):
//   tau_eff = (tau_0 + sqrt(tau_0^2 + 18 C_s^2 Q / rho)) / 2,
//   Q = sqrt(2 Pi_ab Pi_ab).
double smagorinsky_tau_plus(double tau_plus_0, double smagorinsky_cs,
                            double rho, const std::array<double, 6> &pi_neq) {
  // pi_neq = {xx, yy, zz, xy, xz, yz}.
  const double pi_sq = pi_neq[0] * pi_neq[0] + pi_neq[1] * pi_neq[1] +
                       pi_neq[2] * pi_neq[2] +
                       two * (pi_neq[3] * pi_neq[3] + pi_neq[4] * pi_neq[4] +
                              pi_neq[5] * pi_neq[5]);
  const double q_mag = std::sqrt(two * pi_sq);
  return half *
         (tau_plus_0 + std::sqrt(tau_plus_0 * tau_plus_0 +
                                 smagorinsky_closure_factor * smagorinsky_cs *
                                     smagorinsky_cs * q_mag / rho));
}

int wrap_index(int coord, int size) {
  if (coord < 0) return coord + size;
  if (coord >= size) return coord - size;
  return coord;
}

}  // namespace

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
  if (!std::isfinite(units_.dx_m) || units_.dx_m <= 0.0 ||
      !std::isfinite(units_.dt_s) || units_.dt_s <= 0.0 ||
      !std::isfinite(units_.density_kg_m3) || units_.density_kg_m3 <= 0.0 ||
      !std::isfinite(units_.kinematic_viscosity_m2_s) ||
      units_.kinematic_viscosity_m2_s <= 0.0 ||
      !std::isfinite(units_.smagorinsky_cs) || units_.smagorinsky_cs < 0.0) {
    throw std::invalid_argument(
        "LBM physical units must be finite and positive (C_s non-negative)");
  }
  const double tau_p = units_.tau_plus();
  const double tau_m = units_.tau_minus();
  if (!(tau_p > min_relaxation_time && tau_m > min_relaxation_time)) {
    throw std::invalid_argument(
        "LBM relaxation times must exceed 0.5 for stability");
  }
  omega_plus_ = 1.0 / tau_p;
  omega_minus_ = 1.0 / tau_m;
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
    const int ni = wrap_index(i + d3q19_c[q][0], nx);
    const int nj = wrap_index(j + d3q19_c[q][1], ny);
    const int nk = wrap_index(k + d3q19_c[q][2], nz);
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

void LbmSolver::step(std::array<double, 3> body_accel_ms2) {
  const int nx = lattice_.nx;
  const int ny = lattice_.ny;
  const int nz = lattice_.nz;
  const std::size_t n = lattice_.size();
  const auto g_lb = units_.to_lattice_accel(body_accel_ms2);
  const bool has_force = (g_lb[0] != 0.0 || g_lb[1] != 0.0 || g_lb[2] != 0.0);

  constexpr std::size_t parallel_lbm_cell_threshold = 4096;
  // 1. Macroscopic moments + TRT collision + Guo forcing + push streaming
  //    (with halfway stationary/moving-wall bounce-back).
#pragma omp parallel for collapse(2) if (n >= parallel_lbm_cell_threshold)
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
        const double inv_rho = 1.0 / rho;
        const std::array<double, 3> force{rho * g_lb[0], rho * g_lb[1],
                                          rho * g_lb[2]};
        const std::array<double, 3> u{
            (mx + half * force[0]) * inv_rho,
            (my + half * force[1]) * inv_rho,
            (mz + half * force[2]) * inv_rho,
        };
        rho_[idx] = rho;
        ux_[idx] = u[0];
        uy_[idx] = u[1];
        uz_[idx] = u[2];

        std::array<double, d3q19_directions> feq{};
        for (std::size_t q = 0; q < d3q19_directions; ++q)
          feq[q] = d3q19_equilibrium(q, rho, u);

        // Local relaxation rates; with LES the symmetric rate uses tau_eff and
        // the antisymmetric rate follows from the TRT magic parameter.
        double omega_plus = omega_plus_;
        double omega_minus = omega_minus_;
        if (units_.smagorinsky_cs > 0.0) {
          std::array<double, 6> pi_neq{};
          for (std::size_t q = 0; q < d3q19_directions; ++q) {
            const double fneq = f_loc[q] - feq[q];
            const double cx = d3q19_c[q][0], cy = d3q19_c[q][1],
                         cz = d3q19_c[q][2];
            pi_neq[0] += fneq * cx * cx;
            pi_neq[1] += fneq * cy * cy;
            pi_neq[2] += fneq * cz * cz;
            pi_neq[3] += fneq * cx * cy;
            pi_neq[4] += fneq * cx * cz;
            pi_neq[5] += fneq * cy * cz;
          }
          const double tau_plus_eff = smagorinsky_tau_plus(
              units_.tau_plus(), units_.smagorinsky_cs, rho, pi_neq);
          const double tau_minus_eff =
              min_relaxation_time + trt_magic_lambda / (tau_plus_eff - half);
          omega_plus = 1.0 / tau_plus_eff;
          omega_minus = 1.0 / tau_minus_eff;
        }

        // TRT collision: relax symmetric (+) part with omega_plus_ and
        // antisymmetric (-) part with omega_minus_.
        for (std::size_t q = 0; q < d3q19_directions; ++q) {
          const std::size_t q_opp = d3q19_opposite[q];
          const double f_plus = half * (f_loc[q] + f_loc[q_opp]);
          const double f_minus = half * (f_loc[q] - f_loc[q_opp]);
          const double feq_plus = half * (feq[q] + feq[q_opp]);
          const double feq_minus = half * (feq[q] - feq[q_opp]);
          double f_post = f_loc[q] - omega_plus * (f_plus - feq_plus) -
                          omega_minus * (f_minus - feq_minus);

          if (has_force) {
            const double cx = d3q19_c[q][0];
            const double cy = d3q19_c[q][1];
            const double cz = d3q19_c[q][2];
            const double cu = cx * u[0] + cy * u[1] + cz * u[2];
            const double cf = cx * force[0] + cy * force[1] + cz * force[2];
            const double uf =
                u[0] * force[0] + u[1] * force[1] + u[2] * force[2];
            // Guo forcing split into symmetric/antisymmetric TRT parts.
            const double s_plus =
                d3q19_w[q] *
                (inv_two_cs_fourth * 2.0 * cu * cf - inv_cs_squared * uf);
            const double s_minus = d3q19_w[q] * inv_cs_squared * cf;
            f_post += (1.0 - half * omega_plus) * s_plus +
                      (1.0 - half * omega_minus) * s_minus;
          }

          const int ni = wrap_index(i + d3q19_c[q][0], nx);
          const int nj = wrap_index(j + d3q19_c[q][1], ny);
          const int nk = wrap_index(k + d3q19_c[q][2], nz);
          const std::size_t n_idx = lattice_.index(ni, nj, nk);
          if (states_[n_idx] == CellState::solid) {
            // Halfway bounce-back with optional moving-wall momentum injection.
            const double c_dot_uw = d3q19_c[q][0] * wall_ux_[n_idx] +
                                    d3q19_c[q][1] * wall_uy_[n_idx] +
                                    d3q19_c[q][2] * wall_uz_[n_idx];
            f_next_[q_opp * n + idx] = f_post - moving_wall_factor *
                                                    d3q19_w[q] * rho *
                                                    inv_cs_squared * c_dot_uw;
          } else {
            f_next_[q * n + n_idx] = f_post;
          }
        }
      }
    }
  }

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
    const double inv_rho = 1.0 / rho;
    rho_[idx] = rho;
    ux_[idx] = (mx + half * rho * g_lb[0]) * inv_rho;
    uy_[idx] = (my + half * rho * g_lb[1]) * inv_rho;
    uz_[idx] = (mz + half * rho * g_lb[2]) * inv_rho;
  }
}

LbmDiagnostics LbmSolver::diagnostics() const {
  LbmDiagnostics diag;
  const std::size_t n = lattice_.size();
  for (std::size_t idx = 0; idx < n; ++idx) {
    if (states_[idx] == CellState::solid) continue;
    ++diag.fluid_cells;
    diag.total_mass_lb += rho_[idx];
    const double u2 =
        ux_[idx] * ux_[idx] + uy_[idx] * uy_[idx] + uz_[idx] * uz_[idx];
    diag.kinetic_energy_lb += half * rho_[idx] * u2;
    diag.max_speed_lb = std::max(diag.max_speed_lb, std::sqrt(u2));
  }
  diag.max_speed_ms = diag.max_speed_lb * units_.velocity_scale_ms();
  return diag;
}

}  // namespace lbm
