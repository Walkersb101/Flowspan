#include "lbm/nested.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "collision_internal.hpp"

namespace lbm {
namespace {

inline constexpr int refinement_ratio = 2;
inline constexpr int substeps_per_parent_step = 2;
inline constexpr int min_parent_cells_for_interior = 3;
inline constexpr int boundary_margin_cells = 1;
inline constexpr double half_scale = 0.5;
inline constexpr double child_center_offset_in_parent = 0.25;
inline constexpr double cell_center_offset = 0.5;
inline constexpr double snap_epsilon = 1.0e-6;
inline constexpr double fine_volume_ratio = 0.125;  // (1 / 2)^3

bool is_power_of_two(int value) {
  return value >= refinement_ratio && (value & (value - 1)) == 0;
}

int log2_power_of_two(int value) {
  int levels = 0;
  while (value > 1) {
    value >>= 1;
    ++levels;
  }
  return levels;
}

void validate_world_box(const std::array<float, 3> &world_min,
                        const std::array<float, 3> &world_max) {
  for (int axis = 0; axis < 3; ++axis) {
    if (!std::isfinite(world_min[axis]) || !std::isfinite(world_max[axis]) ||
        world_min[axis] >= world_max[axis]) {
      throw std::invalid_argument(
          "World box bounds must be finite with world_min < world_max");
    }
  }
}

// Computes the symmetric 2nd-order non-equilibrium momentum flux tensor
// Pi_neq = {xx, yy, zz, xy, xz, yz} at cell (i, j, k).
std::array<double, 6> compute_pi_neq(const LbmSolver &solver, int i, int j,
                                     int k) {
  const auto f_loc = solver.populations(i, j, k);
  const double rho = solver.density_lb(i, j, k);
  const auto u = solver.velocity_lb(i, j, k);
  std::array<double, 6> pi_neq{};
  for (std::size_t q = 0; q < d3q19_directions; ++q) {
    const double fneq = f_loc[q] - d3q19_equilibrium(q, rho, u);
    const double cx = d3q19_c[q][0];
    const double cy = d3q19_c[q][1];
    const double cz = d3q19_c[q][2];
    pi_neq[0] += fneq * cx * cx;
    pi_neq[1] += fneq * cy * cy;
    pi_neq[2] += fneq * cz * cz;
    pi_neq[3] += fneq * cx * cy;
    pi_neq[4] += fneq * cx * cz;
    pi_neq[5] += fneq * cy * cz;
  }
  return pi_neq;
}

// Reconstructs regularized D3Q19 populations from (rho, u, scaled Pi_neq) and
// includes the exact -0.5 * rho * g_lb Guo forcing momentum shift so that
// LbmSolver::step() recovers velocity u exactly.
std::array<double, d3q19_directions> reconstruct_regularized(
    double rho, const std::array<double, 3> &u,
    const std::array<double, 6> &pi_neq,
    const std::array<double, 3> &target_g_lb) {
  std::array<double, d3q19_directions> f_out{};
  for (std::size_t q = 0; q < d3q19_directions; ++q) {
    const double cx = d3q19_c[q][0];
    const double cy = d3q19_c[q][1];
    const double cz = d3q19_c[q][2];
    const double q_dot_pi =
        (cx * cx - cs_squared) * pi_neq[0] +
        (cy * cy - cs_squared) * pi_neq[1] +
        (cz * cz - cs_squared) * pi_neq[2] +
        detail::two *
            (cx * cy * pi_neq[3] + cx * cz * pi_neq[4] + cy * cz * pi_neq[5]);
    const double f_reg = d3q19_w[q] * inv_two_cs_fourth * q_dot_pi;
    const double c_dot_g =
        cx * target_g_lb[0] + cy * target_g_lb[1] + cz * target_g_lb[2];
    const double f_force_shift =
        -detail::half * d3q19_w[q] * inv_cs_squared * rho * c_dot_g;
    f_out[q] = d3q19_equilibrium(q, rho, u) + f_reg + f_force_shift;
  }
  return f_out;
}

bool contains_world_point(const sim::Lattice3D &lattice,
                          const std::array<float, 3> &pos) {
  const std::array<int, 3> dims{lattice.nx, lattice.ny, lattice.nz};
  for (int axis = 0; axis < 3; ++axis) {
    const float lo = lattice.origin[axis];
    const float hi = lo + static_cast<float>(dims[axis]) * lattice.spacing;
    if (pos[axis] < lo || pos[axis] > hi) return false;
  }
  return true;
}

std::array<double, 3> trilinear_sample_velocity_ms(
    const LbmSolver &solver, const std::array<float, 3> &pos) {
  const auto &lat = solver.lattice();
  const std::array<int, 3> dims{lat.nx, lat.ny, lat.nz};
  std::array<int, 3> i0{};
  std::array<int, 3> i1{};
  std::array<double, 3> frac{};
  for (int axis = 0; axis < 3; ++axis) {
    const double coord = (static_cast<double>(pos[axis]) -
                          static_cast<double>(lat.origin[axis])) /
                             static_cast<double>(lat.spacing) -
                         cell_center_offset;
    const double clamped =
        std::clamp(coord, 0.0, static_cast<double>(dims[axis] - 1));
    const int base = static_cast<int>(std::floor(clamped));
    i0[axis] = std::clamp(base, 0, dims[axis] - 1);
    i1[axis] = std::clamp(base + 1, 0, dims[axis] - 1);
    frac[axis] = clamped - static_cast<double>(i0[axis]);
  }

  std::array<double, 3> u_accum{0.0, 0.0, 0.0};
  double weight_sum = 0.0;
  for (int oz = 0; oz <= 1; ++oz) {
    const double wz = oz == 0 ? (1.0 - frac[2]) : frac[2];
    const int kk = oz == 0 ? i0[2] : i1[2];
    for (int oy = 0; oy <= 1; ++oy) {
      const double wy = oy == 0 ? (1.0 - frac[1]) : frac[1];
      const int jj = oy == 0 ? i0[1] : i1[1];
      for (int ox = 0; ox <= 1; ++ox) {
        const double wx = ox == 0 ? (1.0 - frac[0]) : frac[0];
        const int ii = ox == 0 ? i0[0] : i1[0];
        const double w = wx * wy * wz;
        const auto v = solver.velocity_ms(ii, jj, kk);
        u_accum[0] += w * v[0];
        u_accum[1] += w * v[1];
        u_accum[2] += w * v[2];
        weight_sum += w;
      }
    }
  }
  if (weight_sum > 0.0) {
    const double inv_w = 1.0 / weight_sum;
    u_accum[0] *= inv_w;
    u_accum[1] *= inv_w;
    u_accum[2] *= inv_w;
  }
  return u_accum;
}

}  // namespace

LbmNestedGrid::LbmNestedGrid(sim::Lattice3D base_lattice, LbmUnits base_units) {
  LevelNode root;
  root.solver = std::make_unique<LbmSolver>(base_lattice, base_units);
  root.depth = 0;
  root.parent_index = -1;
  levels_.push_back(std::move(root));
}

void LbmNestedGrid::validate_level_index(int idx) const {
  if (idx < 0 || idx >= level_count()) {
    throw std::out_of_range("LbmNestedGrid level index out of range");
  }
}

LbmSolver &LbmNestedGrid::level(int idx) {
  validate_level_index(idx);
  return *levels_[static_cast<std::size_t>(idx)].solver;
}

const LbmSolver &LbmNestedGrid::level(int idx) const {
  validate_level_index(idx);
  return *levels_[static_cast<std::size_t>(idx)].solver;
}

int LbmNestedGrid::level_depth(int idx) const {
  validate_level_index(idx);
  return levels_[static_cast<std::size_t>(idx)].depth;
}

int LbmNestedGrid::level_parent(int idx) const {
  validate_level_index(idx);
  return levels_[static_cast<std::size_t>(idx)].parent_index;
}

std::array<int, 3> LbmNestedGrid::level_parent_min(int idx) const {
  validate_level_index(idx);
  return levels_[static_cast<std::size_t>(idx)].parent_min;
}

std::array<int, 3> LbmNestedGrid::level_parent_max(int idx) const {
  validate_level_index(idx);
  return levels_[static_cast<std::size_t>(idx)].parent_max;
}

int LbmNestedGrid::add_child_level(int parent_idx,
                                   std::array<float, 3> world_min,
                                   std::array<float, 3> world_max) {
  validate_level_index(parent_idx);
  const auto &parent_node = levels_[static_cast<std::size_t>(parent_idx)];
  const auto &parent_lat = parent_node.solver->lattice();
  const auto &parent_units = parent_node.solver->units();
  const std::array<int, 3> parent_dims{parent_lat.nx, parent_lat.ny,
                                       parent_lat.nz};

  std::array<int, 3> pmin{};
  std::array<int, 3> pmax{};
  for (int axis = 0; axis < 3; ++axis) {
    if (parent_dims[axis] < min_parent_cells_for_interior) {
      throw std::invalid_argument(
          "Parent lattice is too small to host a nested refinement level");
    }
    const double rel_min = (static_cast<double>(world_min[axis]) -
                            static_cast<double>(parent_lat.origin[axis])) /
                           static_cast<double>(parent_lat.spacing);
    const double rel_max = (static_cast<double>(world_max[axis]) -
                            static_cast<double>(parent_lat.origin[axis])) /
                           static_cast<double>(parent_lat.spacing);
    const int snapped_min =
        static_cast<int>(std::floor(rel_min + snap_epsilon));
    const int snapped_max = static_cast<int>(std::ceil(rel_max - snap_epsilon));
    pmin[axis] = std::clamp(snapped_min, boundary_margin_cells,
                            parent_dims[axis] - 2 * boundary_margin_cells);
    pmax[axis] = std::clamp(snapped_max, pmin[axis] + 1,
                            parent_dims[axis] - boundary_margin_cells);
  }

  const float child_spacing =
      parent_lat.spacing * static_cast<float>(half_scale);
  const std::array<float, 3> child_origin{
      parent_lat.origin[0] + static_cast<float>(pmin[0]) * parent_lat.spacing,
      parent_lat.origin[1] + static_cast<float>(pmin[1]) * parent_lat.spacing,
      parent_lat.origin[2] + static_cast<float>(pmin[2]) * parent_lat.spacing,
  };
  const int child_nx = refinement_ratio * (pmax[0] - pmin[0]);
  const int child_ny = refinement_ratio * (pmax[1] - pmin[1]);
  const int child_nz = refinement_ratio * (pmax[2] - pmin[2]);

  // Acoustic scaling: dx_f = dx_c / 2, dt_f = dt_c / 2 => dx / dt = const.
  LbmUnits child_units = parent_units;
  child_units.dx_m = parent_units.dx_m * half_scale;
  child_units.dt_s = parent_units.dt_s * half_scale;

  LevelNode child;
  child.solver = std::make_unique<LbmSolver>(
      sim::Lattice3D(child_nx, child_ny, child_nz, child_spacing, child_origin),
      child_units);
  child.depth = parent_node.depth + 1;
  child.parent_index = parent_idx;
  child.parent_min = pmin;
  child.parent_max = pmax;

  const int child_idx = level_count();
  levels_.push_back(std::move(child));
  levels_[static_cast<std::size_t>(parent_idx)].children.push_back(child_idx);
  return child_idx;
}

int LbmNestedGrid::add_refinement_region(std::array<float, 3> world_min,
                                         std::array<float, 3> world_max,
                                         int refinement_factor,
                                         int buffer_cells) {
  if (!is_power_of_two(refinement_factor)) {
    throw std::invalid_argument(
        "Refinement factor must be a power of 2 greater than or equal to 2");
  }
  if (buffer_cells < 0) {
    throw std::invalid_argument("Buffer cells must be non-negative");
  }
  validate_world_box(world_min, world_max);

  const int total_depths = log2_power_of_two(refinement_factor);
  const double base_dx =
      static_cast<double>(levels_[0].solver->lattice().spacing);

  // Build desired world-space boxes from finest (depth = total_depths) up to
  // coarsest child (depth = 1). Each intermediate level d is padded by
  // buffer_cells of its parent's spacing dx_{d-1} around level d + 1.
  std::vector<std::array<float, 3>> box_min(
      static_cast<std::size_t>(total_depths));
  std::vector<std::array<float, 3>> box_max(
      static_cast<std::size_t>(total_depths));
  box_min[static_cast<std::size_t>(total_depths - 1)] = world_min;
  box_max[static_cast<std::size_t>(total_depths - 1)] = world_max;

  for (int step = total_depths - 2; step >= 0; --step) {
    // Level at index `step` has depth (step + 1) and parent depth `step`.
    const double parent_dx = base_dx * std::pow(half_scale, step);
    const float pad =
        static_cast<float>(static_cast<double>(buffer_cells) * parent_dx);
    for (int axis = 0; axis < 3; ++axis) {
      box_min[static_cast<std::size_t>(step)][axis] =
          box_min[static_cast<std::size_t>(step + 1)][axis] - pad;
      box_max[static_cast<std::size_t>(step)][axis] =
          box_max[static_cast<std::size_t>(step + 1)][axis] + pad;
    }
  }

  int parent_idx = 0;
  for (int step = 0; step < total_depths; ++step) {
    parent_idx =
        add_child_level(parent_idx, box_min[static_cast<std::size_t>(step)],
                        box_max[static_cast<std::size_t>(step)]);
  }
  return parent_idx;
}

void LbmNestedGrid::reset(double rho_lb, std::array<double, 3> u_ms) {
  for (auto &node : levels_) {
    node.solver->reset(rho_lb, u_ms);
  }
}

void LbmNestedGrid::set_solid_box(std::array<float, 3> world_min,
                                  std::array<float, 3> world_max,
                                  std::array<double, 3> wall_velocity_ms) {
  validate_world_box(world_min, world_max);
  for (auto &node : levels_) {
    auto &solver = *node.solver;
    const auto &lat = solver.lattice();
    for (int k = 0; k < lat.nz; ++k) {
      for (int j = 0; j < lat.ny; ++j) {
        for (int i = 0; i < lat.nx; ++i) {
          const auto center = lat.position(i, j, k, {0.5f, 0.5f, 0.5f});
          if (center[0] >= world_min[0] && center[0] <= world_max[0] &&
              center[1] >= world_min[1] && center[1] <= world_max[1] &&
              center[2] >= world_min[2] && center[2] <= world_max[2]) {
            solver.set_solid(i, j, k, wall_velocity_ms);
          }
        }
      }
    }
  }
}

void LbmNestedGrid::prolongate_boundary(int parent_idx, int child_idx,
                                        std::array<double, 3> body_accel_ms2) {
  const auto &parent = *levels_[static_cast<std::size_t>(parent_idx)].solver;
  const auto &child_node = levels_[static_cast<std::size_t>(child_idx)];
  auto &child = *child_node.solver;
  const auto &parent_lat = parent.lattice();
  const auto &child_lat = child.lattice();

  // Under acoustic scaling (dt_f = dt_c / 2), continuous physical viscous
  // stress requires Pi_neq^f = (tau_f / (2 * tau_c)) * Pi_neq^c.
  const double tau_c = parent.units().tau_plus();
  const double tau_f = child.units().tau_plus();
  const double neq_scale = tau_f / (detail::two * tau_c);
  const auto child_g_lb = child.units().to_lattice_accel(body_accel_ms2);

  const int cnx = child_lat.nx;
  const int cny = child_lat.ny;
  const int cnz = child_lat.nz;
  const auto &pmin = child_node.parent_min;

  for (int ck = 0; ck < cnz; ++ck) {
    for (int cj = 0; cj < cny; ++cj) {
      for (int ci = 0; ci < cnx; ++ci) {
        const bool on_shell = (ci == 0 || ci == cnx - 1 || cj == 0 ||
                               cj == cny - 1 || ck == 0 || ck == cnz - 1);
        if (!on_shell) continue;
        if (child.cell_state(ci, cj, ck) == CellState::solid) continue;

        // Child cell center in continuous parent cell-center index space:
        // p_coord = pmin + 0.5 * c_idx - 0.25.
        const double px = static_cast<double>(pmin[0]) +
                          half_scale * static_cast<double>(ci) -
                          child_center_offset_in_parent;
        const double py = static_cast<double>(pmin[1]) +
                          half_scale * static_cast<double>(cj) -
                          child_center_offset_in_parent;
        const double pz = static_cast<double>(pmin[2]) +
                          half_scale * static_cast<double>(ck) -
                          child_center_offset_in_parent;

        // Prefer 3-point quadratic Lagrange interpolation when the full 3x3x3
        // parent stencil is in-bounds and fluid (exact for parabolic profiles
        // such as Poiseuille flow); fall back to monotone trilinear
        // interpolation near domain boundaries or solid obstacles.
        const int ic = static_cast<int>(std::lround(px));
        const int jc = static_cast<int>(std::lround(py));
        const int kc = static_cast<int>(std::lround(pz));
        bool can_quadratic =
            (ic >= 1 && ic <= parent_lat.nx - 2 && jc >= 1 &&
             jc <= parent_lat.ny - 2 && kc >= 1 && kc <= parent_lat.nz - 2);
        if (can_quadratic) {
          for (int dz = -1; dz <= 1 && can_quadratic; ++dz) {
            for (int dy = -1; dy <= 1 && can_quadratic; ++dy) {
              for (int dx = -1; dx <= 1; ++dx) {
                if (parent.cell_state(ic + dx, jc + dy, kc + dz) ==
                    CellState::solid) {
                  can_quadratic = false;
                  break;
                }
              }
            }
          }
        }

        double w_sum = 0.0;
        double rho = 0.0;
        std::array<double, 3> u{0.0, 0.0, 0.0};
        std::array<double, 6> pi_neq{};

        if (can_quadratic) {
          const auto quad_weights = [](double d) {
            return std::array<double, 3>{half_scale * d * (d - 1.0),
                                         1.0 - d * d,
                                         half_scale * d * (d + 1.0)};
          };
          const auto wx = quad_weights(px - static_cast<double>(ic));
          const auto wy = quad_weights(py - static_cast<double>(jc));
          const auto wz = quad_weights(pz - static_cast<double>(kc));
          w_sum = 1.0;
          for (int oz = -1; oz <= 1; ++oz) {
            for (int oy = -1; oy <= 1; ++oy) {
              for (int ox = -1; ox <= 1; ++ox) {
                const double w = wx[static_cast<std::size_t>(ox + 1)] *
                                 wy[static_cast<std::size_t>(oy + 1)] *
                                 wz[static_cast<std::size_t>(oz + 1)];
                const int pi = ic + ox;
                const int pj = jc + oy;
                const int pk = kc + oz;
                rho += w * parent.density_lb(pi, pj, pk);
                const auto pu = parent.velocity_lb(pi, pj, pk);
                u[0] += w * pu[0];
                u[1] += w * pu[1];
                u[2] += w * pu[2];
                const auto p_pi = compute_pi_neq(parent, pi, pj, pk);
                for (std::size_t m = 0; m < 6; ++m) pi_neq[m] += w * p_pi[m];
              }
            }
          }
        } else {
          const int i0 = static_cast<int>(std::floor(px));
          const int j0 = static_cast<int>(std::floor(py));
          const int k0 = static_cast<int>(std::floor(pz));
          const double fx = px - static_cast<double>(i0);
          const double fy = py - static_cast<double>(j0);
          const double fz = pz - static_cast<double>(k0);

          for (int oz = 0; oz <= 1; ++oz) {
            const int pk = std::clamp(k0 + oz, 0, parent_lat.nz - 1);
            const double wz = oz == 0 ? (1.0 - fz) : fz;
            for (int oy = 0; oy <= 1; ++oy) {
              const int pj = std::clamp(j0 + oy, 0, parent_lat.ny - 1);
              const double wy = oy == 0 ? (1.0 - fy) : fy;
              for (int ox = 0; ox <= 1; ++ox) {
                const int pi = std::clamp(i0 + ox, 0, parent_lat.nx - 1);
                if (parent.cell_state(pi, pj, pk) == CellState::solid) continue;
                const double wx = ox == 0 ? (1.0 - fx) : fx;
                const double w = wx * wy * wz;
                w_sum += w;
                rho += w * parent.density_lb(pi, pj, pk);
                const auto pu = parent.velocity_lb(pi, pj, pk);
                u[0] += w * pu[0];
                u[1] += w * pu[1];
                u[2] += w * pu[2];
                const auto p_pi = compute_pi_neq(parent, pi, pj, pk);
                for (std::size_t m = 0; m < 6; ++m) pi_neq[m] += w * p_pi[m];
              }
            }
          }
        }

        if (w_sum <= 0.0) continue;
        const double inv_w = 1.0 / w_sum;
        rho *= inv_w;
        u[0] *= inv_w;
        u[1] *= inv_w;
        u[2] *= inv_w;
        for (std::size_t m = 0; m < 6; ++m) pi_neq[m] *= inv_w * neq_scale;

        const auto f_out = reconstruct_regularized(rho, u, pi_neq, child_g_lb);
        child.set_populations(ci, cj, ck, f_out, rho, u);
      }
    }
  }
}

void LbmNestedGrid::restrict_interior(int parent_idx, int child_idx,
                                      std::array<double, 3> body_accel_ms2) {
  auto &parent = *levels_[static_cast<std::size_t>(parent_idx)].solver;
  const auto &child_node = levels_[static_cast<std::size_t>(child_idx)];
  const auto &child = *child_node.solver;

  // Inverse acoustic-scaling non-equilibrium stress rescaling:
  // Pi_neq^c = (2 * tau_c / tau_f) * Pi_neq^f.
  const double tau_c = parent.units().tau_plus();
  const double tau_f = child.units().tau_plus();
  const double neq_scale = (detail::two * tau_c) / tau_f;
  const auto parent_g_lb = parent.units().to_lattice_accel(body_accel_ms2);

  const auto &pmin = child_node.parent_min;
  const auto &pmax = child_node.parent_max;

  // Restrict only strictly interior parent cells (excluding the 1-cell overlap
  // ring whose outer child faces were overwritten by prolongation).
  for (int pk = pmin[2] + boundary_margin_cells;
       pk < pmax[2] - boundary_margin_cells; ++pk) {
    for (int pj = pmin[1] + boundary_margin_cells;
         pj < pmax[1] - boundary_margin_cells; ++pj) {
      for (int pi = pmin[0] + boundary_margin_cells;
           pi < pmax[0] - boundary_margin_cells; ++pi) {
        if (parent.cell_state(pi, pj, pk) == CellState::solid) continue;

        const int ci_base = refinement_ratio * (pi - pmin[0]);
        const int cj_base = refinement_ratio * (pj - pmin[1]);
        const int ck_base = refinement_ratio * (pk - pmin[2]);

        int fluid_count = 0;
        double rho = 0.0;
        std::array<double, 3> u{0.0, 0.0, 0.0};
        std::array<double, 6> pi_neq{};

        for (int oz = 0; oz < refinement_ratio; ++oz) {
          for (int oy = 0; oy < refinement_ratio; ++oy) {
            for (int ox = 0; ox < refinement_ratio; ++ox) {
              const int ci = ci_base + ox;
              const int cj = cj_base + oy;
              const int ck = ck_base + oz;
              if (child.cell_state(ci, cj, ck) == CellState::solid) continue;
              ++fluid_count;
              rho += child.density_lb(ci, cj, ck);
              const auto cu = child.velocity_lb(ci, cj, ck);
              u[0] += cu[0];
              u[1] += cu[1];
              u[2] += cu[2];
              const auto c_pi = compute_pi_neq(child, ci, cj, ck);
              for (std::size_t m = 0; m < 6; ++m) pi_neq[m] += c_pi[m];
            }
          }
        }

        if (fluid_count == 0) continue;
        const double inv_count = 1.0 / static_cast<double>(fluid_count);
        rho *= inv_count;
        u[0] *= inv_count;
        u[1] *= inv_count;
        u[2] *= inv_count;
        for (std::size_t m = 0; m < 6; ++m) pi_neq[m] *= inv_count * neq_scale;

        const auto f_out = reconstruct_regularized(rho, u, pi_neq, parent_g_lb);
        parent.set_populations(pi, pj, pk, f_out, rho, u);
      }
    }
  }
}

void LbmNestedGrid::step_level(int level_idx,
                               std::array<double, 3> body_accel_ms2) {
  auto &node = levels_[static_cast<std::size_t>(level_idx)];
  node.solver->step(body_accel_ms2);

  for (int child_idx : node.children) {
    for (int sub = 0; sub < substeps_per_parent_step; ++sub) {
      prolongate_boundary(level_idx, child_idx, body_accel_ms2);
      step_level(child_idx, body_accel_ms2);
    }
    // Refresh child's outer boundary shell after the final substep so periodic
    // wrap-around from the child solver does not pollute boundary queries.
    prolongate_boundary(level_idx, child_idx, body_accel_ms2);
    restrict_interior(level_idx, child_idx, body_accel_ms2);
  }
}

void LbmNestedGrid::step(std::array<double, 3> body_accel_ms2) {
  step_level(0, body_accel_ms2);
}

std::array<double, 3> LbmNestedGrid::sample_world_velocity(
    std::array<float, 3> pos) const {
  int best_idx = 0;
  int best_depth = -1;
  for (int idx = 0; idx < level_count(); ++idx) {
    const auto &node = levels_[static_cast<std::size_t>(idx)];
    if (node.depth > best_depth &&
        contains_world_point(node.solver->lattice(), pos)) {
      best_idx = idx;
      best_depth = node.depth;
    }
  }
  return trilinear_sample_velocity_ms(
      *levels_[static_cast<std::size_t>(best_idx)].solver, pos);
}

LbmDiagnostics LbmNestedGrid::diagnostics() const {
  LbmDiagnostics total;
  for (const auto &node : levels_) {
    const auto d = node.solver->diagnostics();
    const double volume_weight = std::pow(fine_volume_ratio, node.depth);
    total.fluid_cells += d.fluid_cells;
    total.total_mass_lb += d.total_mass_lb * volume_weight;
    total.kinetic_energy_lb += d.kinetic_energy_lb * volume_weight;
    total.max_speed_lb = std::max(total.max_speed_lb, d.max_speed_lb);
    total.max_speed_ms = std::max(total.max_speed_ms, d.max_speed_ms);
  }
  return total;
}

void LbmNestedGrid::rescale_dt(double new_base_dt_s) {
  // Validate level 0 first (under acoustic scaling, finer levels have larger
  // nu_lb = nu * dt / dx^2 = 2^depth * nu_lb_0, so level 0 is the tightest
  // tau_plus bound).
  levels_[0].solver->rescale_dt(new_base_dt_s);
  for (std::size_t idx = 1; idx < levels_.size(); ++idx) {
    const double level_dt =
        new_base_dt_s / static_cast<double>(1 << levels_[idx].depth);
    levels_[idx].solver->rescale_dt(level_dt);
  }
}

}  // namespace lbm
