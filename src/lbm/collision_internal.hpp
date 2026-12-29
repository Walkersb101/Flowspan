#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "lbm/d3q19.hpp"
#include "lbm/solver.hpp"

namespace lbm::detail {

inline constexpr double min_relaxation_time = 0.5;
inline constexpr double half = 0.5;
inline constexpr double two = 2.0;
inline constexpr double spacing_match_tolerance = 1e-6;
// Smagorinsky closure constant: 4 * (1/cs^2)^2 * (1/2) = 18 in
// tau_eff = (tau_0 + sqrt(tau_0^2 + 18 C_s^2 Q / rho)) / 2.
inline constexpr double smagorinsky_closure_factor = 18.0;
inline constexpr std::size_t parallel_lbm_cell_threshold = 32768;

inline void validate_units(const LbmUnits &units) {
  if (!std::isfinite(units.dx_m) || units.dx_m <= 0.0 ||
      !std::isfinite(units.dt_s) || units.dt_s <= 0.0 ||
      !std::isfinite(units.density_kg_m3) || units.density_kg_m3 <= 0.0 ||
      !std::isfinite(units.kinematic_viscosity_m2_s) ||
      units.kinematic_viscosity_m2_s <= 0.0 ||
      !std::isfinite(units.smagorinsky_cs) || units.smagorinsky_cs < 0.0) {
    throw std::invalid_argument(
        "LBM physical units must be finite and positive (C_s non-negative)");
  }
  const double tau_p = units.tau_plus();
  const double tau_m = units.tau_minus();
  if (!(tau_p > min_relaxation_time && tau_m > min_relaxation_time)) {
    throw std::invalid_argument(
        "LBM relaxation times must exceed 0.5 for stability");
  }
}

inline int wrap_index(int coord, int size) {
  if (coord < 0) return coord + size;
  if (coord >= size) return coord - size;
  return coord;
}

// Halfway bounce-back for the population incident on a moving wall.
inline double reflect_wall_population(std::size_t q, double incident,
                                      double rho, double wall_ux,
                                      double wall_uy, double wall_uz) {
  const auto [cx, cy, cz] = d3q19_c[q];
  const double wall_dot = cx * wall_ux + cy * wall_uy + cz * wall_uz;
  return incident - two * d3q19_w[q] * rho * inv_cs_squared * wall_dot;
}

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
inline double smagorinsky_tau_plus(double tau_plus_0, double smagorinsky_cs,
                                   double rho,
                                   const std::array<double, 6> &pi_neq) {
  if (!(rho > 0.0)) return tau_plus_0;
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

// Computes local TRT (+ optional Smagorinsky LES + Guo forcing) post-collision
// populations for a single fluid cell.
inline std::array<double, d3q19_directions> collide_trt_cell(
    const std::array<double, d3q19_directions> &f_loc, double rho,
    const std::array<double, 3> &u, const std::array<double, 3> &force,
    bool has_force, const LbmUnits &units, double base_omega_plus,
    double base_omega_minus) {
  std::array<double, d3q19_directions> feq{};
  for (std::size_t q = 0; q < d3q19_directions; ++q)
    feq[q] = d3q19_equilibrium(q, rho, u);

  double omega_plus = base_omega_plus;
  double omega_minus = base_omega_minus;
  if (units.smagorinsky_cs > 0.0) {
    std::array<double, 6> pi_neq{};
    for (std::size_t q = 0; q < d3q19_directions; ++q) {
      const double fneq = f_loc[q] - feq[q];
      const double cx = d3q19_c[q][0], cy = d3q19_c[q][1], cz = d3q19_c[q][2];
      pi_neq[0] += fneq * cx * cx;
      pi_neq[1] += fneq * cy * cy;
      pi_neq[2] += fneq * cz * cz;
      pi_neq[3] += fneq * cx * cy;
      pi_neq[4] += fneq * cx * cz;
      pi_neq[5] += fneq * cy * cz;
    }
    const double tau_plus_eff = smagorinsky_tau_plus(
        units.tau_plus(), units.smagorinsky_cs, rho, pi_neq);
    const double tau_minus_eff =
        min_relaxation_time + trt_magic_lambda / (tau_plus_eff - half);
    omega_plus = 1.0 / tau_plus_eff;
    omega_minus = 1.0 / tau_minus_eff;
  }

  std::array<double, d3q19_directions> f_post{};
  for (std::size_t q = 0; q < d3q19_directions; ++q) {
    const std::size_t q_opp = d3q19_opposite[q];
    const double f_plus = half * (f_loc[q] + f_loc[q_opp]);
    const double f_minus = half * (f_loc[q] - f_loc[q_opp]);
    const double feq_plus = half * (feq[q] + feq[q_opp]);
    const double feq_minus = half * (feq[q] - feq[q_opp]);
    double val = f_loc[q] - omega_plus * (f_plus - feq_plus) -
                 omega_minus * (f_minus - feq_minus);

    if (has_force) {
      const double cx = d3q19_c[q][0];
      const double cy = d3q19_c[q][1];
      const double cz = d3q19_c[q][2];
      const double cu = cx * u[0] + cy * u[1] + cz * u[2];
      const double cf = cx * force[0] + cy * force[1] + cz * force[2];
      const double uf = u[0] * force[0] + u[1] * force[1] + u[2] * force[2];
      const double s_plus = d3q19_w[q] * (inv_two_cs_fourth * two * cu * cf -
                                          inv_cs_squared * uf);
      const double s_minus = d3q19_w[q] * inv_cs_squared * cf;
      val += (1.0 - half * omega_plus) * s_plus +
             (1.0 - half * omega_minus) * s_minus;
    }
    f_post[q] = val;
  }

  // Positivity-preserving limiter: if over-relaxation on a sharp transient
  // produces any negative population while equilibrium is non-negative, blend
  // convexly toward feq to preserve mass and prevent rho <= 0 blowup.
  bool any_negative = false;
  for (std::size_t q = 0; q < d3q19_directions; ++q) {
    if (f_post[q] < 0.0) {
      any_negative = true;
      break;
    }
  }
  if (any_negative) {
    double alpha = 1.0;
    for (std::size_t q = 0; q < d3q19_directions; ++q) {
      if (f_post[q] < 0.0 && feq[q] >= 0.0) {
        const double denom = feq[q] - f_post[q];
        if (denom > 0.0) alpha = std::min(alpha, feq[q] / denom);
      }
    }
    alpha = std::clamp(alpha, 0.0, 1.0);
    for (std::size_t q = 0; q < d3q19_directions; ++q) {
      f_post[q] = feq[q] + alpha * (f_post[q] - feq[q]);
    }
  }
  return f_post;
}

}  // namespace lbm::detail
