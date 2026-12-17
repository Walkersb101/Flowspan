#include "lbm/peer.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "collision_internal.hpp"

namespace lbm {
namespace {

inline constexpr int ghost_layers_total = 2;

}  // namespace

LbmPeer::LbmPeer(int rank, int num_ranks, sim::Lattice3D global_lattice,
                 LbmHaloExchange &exchange, LbmUnits units)
    : rank_(rank),
      num_ranks_(num_ranks),
      global_lattice_(global_lattice),
      exchange_(exchange),
      units_(units) {
  if (num_ranks_ <= 0)
    throw std::invalid_argument("LbmPeer num_ranks must be positive");
  if (rank_ < 0 || rank_ >= num_ranks_)
    throw std::invalid_argument("LbmPeer rank out of range");
  if (global_lattice_.nx < num_ranks_) {
    throw std::invalid_argument(
        "LbmPeer global nx must be at least num_ranks for x-slab "
        "decomposition");
  }
  detail::validate_units(units_);

  const int base = global_lattice_.nx / num_ranks_;
  const int rem = global_lattice_.nx % num_ranks_;
  nx_local_ = base + (rank_ < rem ? 1 : 0);
  x_offset_ = rank_ * base + std::min(rank_, rem);
  padded_nx_ = nx_local_ + ghost_layers_total;

  const std::size_t n = padded_size();
  states_.assign(n, CellState::fluid);
  f_.assign(d3q19_directions * n, 0.0);
  f_next_.assign(d3q19_directions * n, 0.0);
  rho_.assign(n, 1.0);
  ux_.assign(n, 0.0);
  uy_.assign(n, 0.0);
  uz_.assign(n, 0.0);
  wall_ux_.assign(n, 0.0);
  wall_uy_.assign(n, 0.0);
  wall_uz_.assign(n, 0.0);

  const std::size_t halo_n = halo_value_count();
  send_left_.assign(halo_n, 0.0);
  send_right_.assign(halo_n, 0.0);
  recv_left_.assign(halo_n, 0.0);
  recv_right_.assign(halo_n, 0.0);

  omega_plus_ = 1.0 / units_.tau_plus();
  omega_minus_ = 1.0 / units_.tau_minus();
  reset();
}

void LbmPeer::reset(double rho_lb, std::array<double, 3> u_ms) {
  if (!std::isfinite(rho_lb) || rho_lb <= 0.0)
    throw std::invalid_argument("Initial lattice density must be positive");
  const auto u_lb = units_.to_lattice_velocity(u_ms);
  const std::size_t n = padded_size();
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

void LbmPeer::set_solid_at(int padded_i, int j, int k,
                           const std::array<double, 3> &u_lb) {
  const std::size_t idx = index(padded_i, j, k);
  states_[idx] = CellState::solid;
  wall_ux_[idx] = u_lb[0];
  wall_uy_[idx] = u_lb[1];
  wall_uz_[idx] = u_lb[2];
  ux_[idx] = u_lb[0];
  uy_[idx] = u_lb[1];
  uz_[idx] = u_lb[2];
}

void LbmPeer::set_fluid_at(int padded_i, int j, int k) {
  const std::size_t idx = index(padded_i, j, k);
  states_[idx] = CellState::fluid;
  wall_ux_[idx] = wall_uy_[idx] = wall_uz_[idx] = 0.0;
}

void LbmPeer::set_solid(int global_i, int j, int k,
                        std::array<double, 3> wall_velocity_ms) {
  if (global_i < 0 || global_i >= global_lattice_.nx || j < 0 ||
      j >= global_lattice_.ny || k < 0 || k >= global_lattice_.nz) {
    throw std::out_of_range("LbmPeer::set_solid global index out of range");
  }
  const auto u_lb = units_.to_lattice_velocity(wall_velocity_ms);
  if (owns_global_x(global_i)) {
    set_solid_at(global_i - x_offset_ + 1, j, k, u_lb);
  }
  const int left_global =
      (x_offset_ - 1 + global_lattice_.nx) % global_lattice_.nx;
  if (global_i == left_global) {
    set_solid_at(0, j, k, u_lb);
  }
  const int right_global = (x_offset_ + nx_local_) % global_lattice_.nx;
  if (global_i == right_global) {
    set_solid_at(nx_local_ + 1, j, k, u_lb);
  }
}

void LbmPeer::set_fluid(int global_i, int j, int k) {
  if (global_i < 0 || global_i >= global_lattice_.nx || j < 0 ||
      j >= global_lattice_.ny || k < 0 || k >= global_lattice_.nz) {
    throw std::out_of_range("LbmPeer::set_fluid global index out of range");
  }
  if (owns_global_x(global_i)) {
    set_fluid_at(global_i - x_offset_ + 1, j, k);
  }
  const int left_global =
      (x_offset_ - 1 + global_lattice_.nx) % global_lattice_.nx;
  if (global_i == left_global) {
    set_fluid_at(0, j, k);
  }
  const int right_global = (x_offset_ + nx_local_) % global_lattice_.nx;
  if (global_i == right_global) {
    set_fluid_at(nx_local_ + 1, j, k);
  }
}

void LbmPeer::refill_fluid_cell(int global_i, int j, int k,
                                std::array<double, 3> fallback_velocity_ms) {
  if (global_i < 0 || global_i >= global_lattice_.nx || j < 0 ||
      j >= global_lattice_.ny || k < 0 || k >= global_lattice_.nz) {
    throw std::out_of_range(
        "LbmPeer::refill_fluid_cell global index out of range");
  }
  if (owns_global_x(global_i)) {
    const int padded_i = global_i - x_offset_ + 1;
    const std::size_t idx = index(padded_i, j, k);
    if (states_[idx] == CellState::solid) {
      const int ny = global_lattice_.ny;
      const int nz = global_lattice_.nz;
      double rho_sum = 0.0;
      std::array<double, 3> u_sum{0.0, 0.0, 0.0};
      int count = 0;
      for (std::size_t q = 1; q < d3q19_directions; ++q) {
        const int ni = padded_i + d3q19_c[q][0];
        if (ni < 1 || ni > nx_local_) continue;
        const int nj = detail::wrap_index(j + d3q19_c[q][1], ny);
        const int nk = detail::wrap_index(k + d3q19_c[q][2], nz);
        const std::size_t n_idx = index(ni, nj, nk);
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
      const std::size_t n = padded_size();
      for (std::size_t q = 0; q < d3q19_directions; ++q) {
        f_[q * n + idx] = d3q19_equilibrium(q, rho_init, u_init);
      }
    }
  }
  const int left_global =
      (x_offset_ - 1 + global_lattice_.nx) % global_lattice_.nx;
  if (global_i == left_global) {
    set_fluid_at(0, j, k);
  }
  const int right_global = (x_offset_ + nx_local_) % global_lattice_.nx;
  if (global_i == right_global) {
    set_fluid_at(nx_local_ + 1, j, k);
  }
}

void LbmPeer::step(std::array<double, 3> body_accel_ms2) {
  const int ny = global_lattice_.ny;
  const int nz = global_lattice_.nz;
  const std::size_t n = padded_size();
  const std::size_t interior_cells = std::size_t(nx_local_) * ny * nz;
  const auto g_lb = units_.to_lattice_accel(body_accel_ms2);
  const bool has_force = (g_lb[0] != 0.0 || g_lb[1] != 0.0 || g_lb[2] != 0.0);

  // 1. Collide & push-stream on interior cells padded_i in [1, nx_local_].
  //    Outgoing populations crossing x-seams land in ghost planes 0 and
  //    nx_local_ + 1; links hitting solid ghost cells bounce back locally.
#pragma omp parallel for collapse( \
        2) if (interior_cells >= detail::parallel_lbm_cell_threshold)
  for (int k = 0; k < nz; ++k) {
    for (int j = 0; j < ny; ++j) {
      for (int i = 1; i <= nx_local_; ++i) {
        const std::size_t idx = index(i, j, k);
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
            (mx + detail::half * force[0]) * inv_rho,
            (my + detail::half * force[1]) * inv_rho,
            (mz + detail::half * force[2]) * inv_rho,
        };
        rho_[idx] = rho;
        ux_[idx] = u[0];
        uy_[idx] = u[1];
        uz_[idx] = u[2];

        const auto f_post = detail::collide_trt_cell(
            f_loc, rho, u, force, has_force, units_, omega_plus_, omega_minus_);

        for (std::size_t q = 0; q < d3q19_directions; ++q) {
          const int ni = i + d3q19_c[q][0];
          const int nj = detail::wrap_index(j + d3q19_c[q][1], ny);
          const int nk = detail::wrap_index(k + d3q19_c[q][2], nz);
          const std::size_t n_idx = index(ni, nj, nk);
          if (states_[n_idx] == CellState::solid) {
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

  // 2. Pack the 5 outgoing D3Q19 populations on each ghost plane and exchange.
  for (std::size_t d = 0; d < d3q19_x_halo_directions; ++d) {
    const std::size_t q_neg = d3q19_neg_x_dirs[d];
    const std::size_t q_pos = d3q19_pos_x_dirs[d];
    for (int k = 0; k < nz; ++k) {
      for (int j = 0; j < ny; ++j) {
        const std::size_t slot = (d * std::size_t(nz) + k) * ny + j;
        send_left_[slot] = f_next_[q_neg * n + index(0, j, k)];
        send_right_[slot] = f_next_[q_pos * n + index(nx_local_ + 1, j, k)];
      }
    }
  }

  const std::size_t expected_halo = halo_value_count();
  exchange_.exchange(send_left_, send_right_, recv_left_, recv_right_);
  if (recv_left_.size() != expected_halo ||
      recv_right_.size() != expected_halo) {
    throw std::runtime_error("Unexpected LBM halo exchange payload size");
  }

  // 3. Unpack received +x populations into padded_i = 1 and -x populations into
  //    padded_i = nx_local_. Skip solid targets and links whose source ghost
  //    cell is solid (those links already bounced back locally in step 1).
  for (std::size_t d = 0; d < d3q19_x_halo_directions; ++d) {
    const std::size_t q_pos = d3q19_pos_x_dirs[d];
    const std::size_t q_neg = d3q19_neg_x_dirs[d];
    for (int k = 0; k < nz; ++k) {
      for (int j = 0; j < ny; ++j) {
        const std::size_t slot = (d * std::size_t(nz) + k) * ny + j;

        const std::size_t left_dst = index(1, j, k);
        if (states_[left_dst] == CellState::fluid) {
          const int src_j = detail::wrap_index(j - d3q19_c[q_pos][1], ny);
          const int src_k = detail::wrap_index(k - d3q19_c[q_pos][2], nz);
          if (states_[index(0, src_j, src_k)] == CellState::fluid) {
            f_next_[q_pos * n + left_dst] = recv_left_[slot];
          }
        }

        const std::size_t right_dst = index(nx_local_, j, k);
        if (states_[right_dst] == CellState::fluid) {
          const int src_j = detail::wrap_index(j - d3q19_c[q_neg][1], ny);
          const int src_k = detail::wrap_index(k - d3q19_c[q_neg][2], nz);
          if (states_[index(nx_local_ + 1, src_j, src_k)] == CellState::fluid) {
            f_next_[q_neg * n + right_dst] = recv_right_[slot];
          }
        }
      }
    }
  }

  // 4. Swap population buffers and refresh interior macroscopic fields.
  f_.swap(f_next_);

  for (int k = 0; k < nz; ++k) {
    for (int j = 0; j < ny; ++j) {
      for (int i = 1; i <= nx_local_; ++i) {
        const std::size_t idx = index(i, j, k);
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
        ux_[idx] = (mx + detail::half * rho * g_lb[0]) * inv_rho;
        uy_[idx] = (my + detail::half * rho * g_lb[1]) * inv_rho;
        uz_[idx] = (mz + detail::half * rho * g_lb[2]) * inv_rho;
      }
    }
  }
}

CellState LbmPeer::cell_state(int local_i, int j, int k) const {
  assert(local_i >= 0 && local_i < nx_local_);
  return states_[index(local_i + 1, j, k)];
}

CellState LbmPeer::padded_cell_state(int padded_i, int j, int k) const {
  assert(padded_i >= 0 && padded_i < padded_nx_);
  return states_[index(padded_i, j, k)];
}

double LbmPeer::density_lb(int local_i, int j, int k) const {
  assert(local_i >= 0 && local_i < nx_local_);
  return rho_[index(local_i + 1, j, k)];
}

double LbmPeer::gauge_pressure_pa(int local_i, int j, int k) const {
  return units_.to_gauge_pressure_pa(density_lb(local_i, j, k));
}

std::array<double, 3> LbmPeer::velocity_lb(int local_i, int j, int k) const {
  assert(local_i >= 0 && local_i < nx_local_);
  const std::size_t idx = index(local_i + 1, j, k);
  return {ux_[idx], uy_[idx], uz_[idx]};
}

std::array<double, 3> LbmPeer::velocity_ms(int local_i, int j, int k) const {
  return units_.to_world_velocity(velocity_lb(local_i, j, k));
}

double LbmPeer::density_lb_global(int global_i, int j, int k) const {
  assert(owns_global_x(global_i));
  return density_lb(global_i - x_offset_, j, k);
}

std::array<double, 3> LbmPeer::velocity_ms_global(int global_i, int j,
                                                  int k) const {
  assert(owns_global_x(global_i));
  return velocity_ms(global_i - x_offset_, j, k);
}

LbmDiagnostics LbmPeer::diagnostics() const {
  LbmDiagnostics diag;
  const int ny = global_lattice_.ny;
  const int nz = global_lattice_.nz;
  for (int k = 0; k < nz; ++k) {
    for (int j = 0; j < ny; ++j) {
      for (int i = 1; i <= nx_local_; ++i) {
        const std::size_t idx = index(i, j, k);
        if (states_[idx] == CellState::solid) continue;
        ++diag.fluid_cells;
        diag.total_mass_lb += rho_[idx];
        const double u2 =
            ux_[idx] * ux_[idx] + uy_[idx] * uy_[idx] + uz_[idx] * uz_[idx];
        diag.kinetic_energy_lb += detail::half * rho_[idx] * u2;
        diag.max_speed_lb = std::max(diag.max_speed_lb, std::sqrt(u2));
      }
    }
  }
  diag.max_speed_ms = diag.max_speed_lb * units_.velocity_scale_ms();
  return diag;
}

}  // namespace lbm
