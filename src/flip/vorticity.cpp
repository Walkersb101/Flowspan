#include "flip/vorticity.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include "flip/parallel.hpp"

namespace flip {
namespace {

// Minimum cell count before spawning OpenMP threads for grid-sized loops.
constexpr std::size_t kParallelCellThreshold = parallel_particle_threshold;
// Small floor on |grad(|omega|)| to avoid division by zero and suppress
// amplification of floating-point noise in near-irrotational regions.
constexpr float kGradientEpsilon = 1e-6f;
// Minimum cells along each axis required to have at least one interior cell for
// central finite differences.
constexpr int kMinStencilExtent = 3;

}  // namespace

void apply_vorticity_confinement(MacGrid &grid, float dt, float strength) {
  if (!std::isfinite(dt) || dt <= 0.0f)
    throw std::invalid_argument("Time step must be finite and positive");
  if (!std::isfinite(strength) || strength < 0.0f)
    throw std::invalid_argument(
        "Vorticity confinement strength must be finite and non-negative");
  if (strength == 0.0f) return;

  const auto &cells = grid.cells;
  const int nx = cells.nx;
  const int ny = cells.ny;
  const int nz = cells.nz;
  if (nx < kMinStencilExtent || ny < kMinStencilExtent ||
      nz < kMinStencilExtent)
    return;

  const std::size_t cell_count = cells.size();
  const float h = cells.spacing;
  const float inv_2h = 0.5f / h;
  const float scale = strength * h;
  const bool run_parallel = cell_count >= parallel_cell_threshold;

  // Stage 1: Interpolate staggered MAC velocities to cell centers.
  std::vector<float> uc(cell_count, 0.0f);
  std::vector<float> vc(cell_count, 0.0f);
  std::vector<float> wc(cell_count, 0.0f);

#pragma omp parallel for if (run_parallel)
  for (int k = 0; k < nz; ++k) {
    for (int j = 0; j < ny; ++j) {
      for (int i = 0; i < nx; ++i) {
        const std::size_t idx = cells.index(i, j, k);
        uc[idx] =
            0.5f * (grid.velocity.u(i, j, k) + grid.velocity.u(i + 1, j, k));
        vc[idx] =
            0.5f * (grid.velocity.v(i, j, k) + grid.velocity.v(i, j + 1, k));
        wc[idx] =
            0.5f * (grid.velocity.w(i, j, k) + grid.velocity.w(i, j, k + 1));
      }
    }
  }

  // Stage 2: Compute cell-centered vorticity omega = curl(u_c) and |omega| via
  // central differences on interior fluid cells.
  std::vector<float> omega_x(cell_count, 0.0f);
  std::vector<float> omega_y(cell_count, 0.0f);
  std::vector<float> omega_z(cell_count, 0.0f);
  std::vector<float> omega_mag(cell_count, 0.0f);
  std::vector<uint8_t> interior_mask(cell_count, 0);

  const std::size_t stride_y = static_cast<std::size_t>(nx);
  const std::size_t stride_z = static_cast<std::size_t>(nx) * ny;

#pragma omp parallel for if (run_parallel)
  for (int k = 1; k < nz - 1; ++k) {
    for (int j = 1; j < ny - 1; ++j) {
      const std::size_t row_base = cells.index(0, j, k);
#pragma omp simd
      for (int i = 1; i < nx - 1; ++i) {
        const std::size_t idx = row_base + static_cast<std::size_t>(i);
        const bool interior_fluid =
            (grid.cell_types[idx] == CellType::fluid) &
            (grid.cell_types[idx - 1] == CellType::fluid) &
            (grid.cell_types[idx + 1] == CellType::fluid) &
            (grid.cell_types[idx - stride_y] == CellType::fluid) &
            (grid.cell_types[idx + stride_y] == CellType::fluid) &
            (grid.cell_types[idx - stride_z] == CellType::fluid) &
            (grid.cell_types[idx + stride_z] == CellType::fluid);
        interior_mask[idx] = interior_fluid ? 1 : 0;
        const float mask = interior_fluid ? 1.0f : 0.0f;

        const float dw_dy = (wc[idx + stride_y] - wc[idx - stride_y]) * inv_2h;
        const float dv_dz = (vc[idx + stride_z] - vc[idx - stride_z]) * inv_2h;
        const float du_dz = (uc[idx + stride_z] - uc[idx - stride_z]) * inv_2h;
        const float dw_dx = (wc[idx + 1] - wc[idx - 1]) * inv_2h;
        const float dv_dx = (vc[idx + 1] - vc[idx - 1]) * inv_2h;
        const float du_dy = (uc[idx + stride_y] - uc[idx - stride_y]) * inv_2h;

        const float ox = (dw_dy - dv_dz) * mask;
        const float oy = (du_dz - dw_dx) * mask;
        const float oz = (dv_dx - du_dy) * mask;
        omega_x[idx] = ox;
        omega_y[idx] = oy;
        omega_z[idx] = oz;
        omega_mag[idx] = std::sqrt(ox * ox + oy * oy + oz * oz);
      }
    }
  }

  // Stage 3: Compute normalized vorticity-magnitude gradient
  // N = grad(|omega|) / (|grad(|omega|)| + eps) and confinement acceleration
  // f = strength * h * (N x omega) on interior fluid cells.
  std::vector<float> fx(cell_count, 0.0f);
  std::vector<float> fy(cell_count, 0.0f);
  std::vector<float> fz(cell_count, 0.0f);

#pragma omp parallel for if (run_parallel)
  for (int k = 1; k < nz - 1; ++k) {
    for (int j = 1; j < ny - 1; ++j) {
      const std::size_t row_base = cells.index(0, j, k);
#pragma omp simd
      for (int i = 1; i < nx - 1; ++i) {
        const std::size_t idx = row_base + static_cast<std::size_t>(i);
        const bool valid_grad_stencil =
            interior_mask[idx] & interior_mask[idx - 1] &
            interior_mask[idx + 1] & interior_mask[idx - stride_y] &
            interior_mask[idx + stride_y] & interior_mask[idx - stride_z] &
            interior_mask[idx + stride_z];
        const float mask = valid_grad_stencil ? 1.0f : 0.0f;

        const float eta_x = (omega_mag[idx + 1] - omega_mag[idx - 1]) * inv_2h;
        const float eta_y =
            (omega_mag[idx + stride_y] - omega_mag[idx - stride_y]) * inv_2h;
        const float eta_z =
            (omega_mag[idx + stride_z] - omega_mag[idx - stride_z]) * inv_2h;
        const float eta_norm =
            std::sqrt(eta_x * eta_x + eta_y * eta_y + eta_z * eta_z);
        const float inv_eta = 1.0f / (eta_norm + kGradientEpsilon);

        const float nx_dir = eta_x * inv_eta;
        const float ny_dir = eta_y * inv_eta;
        const float nz_dir = eta_z * inv_eta;

        const float ox = omega_x[idx];
        const float oy = omega_y[idx];
        const float oz = omega_z[idx];

        fx[idx] = scale * (ny_dir * oz - nz_dir * oy) * mask;
        fy[idx] = scale * (nz_dir * ox - nx_dir * oz) * mask;
        fz[idx] = scale * (nx_dir * oy - ny_dir * ox) * mask;
      }
    }
  }

  // Stage 4: Average cell-centered confinement accelerations to interior MAC
  // faces adjacent to fluid cells and apply u += dt * f_face. Outer wall faces
  // are skipped.
  const float half_dt = 0.5f * dt;

#pragma omp parallel for if (run_parallel)
  for (int k = 0; k < nz; ++k) {
    for (int j = 0; j < ny; ++j) {
      for (int i = 1; i < nx; ++i) {
        const std::size_t right = cells.index(i, j, k);
        const std::size_t left = right - 1;
        if (grid.cell_types[left] == CellType::fluid &&
            grid.cell_types[right] == CellType::fluid) {
          grid.velocity.u(i, j, k) += half_dt * (fx[left] + fx[right]);
        }
      }
    }
  }

#pragma omp parallel for if (run_parallel)
  for (int k = 0; k < nz; ++k) {
    for (int j = 1; j < ny; ++j) {
      for (int i = 0; i < nx; ++i) {
        const std::size_t upper = cells.index(i, j, k);
        const std::size_t lower = upper - stride_y;
        if (grid.cell_types[lower] == CellType::fluid &&
            grid.cell_types[upper] == CellType::fluid) {
          grid.velocity.v(i, j, k) += half_dt * (fy[lower] + fy[upper]);
        }
      }
    }
  }

#pragma omp parallel for if (run_parallel)
  for (int k = 1; k < nz; ++k) {
    for (int j = 0; j < ny; ++j) {
      for (int i = 0; i < nx; ++i) {
        const std::size_t front = cells.index(i, j, k);
        const std::size_t back = front - stride_z;
        if (grid.cell_types[back] == CellType::fluid &&
            grid.cell_types[front] == CellType::fluid) {
          grid.velocity.w(i, j, k) += half_dt * (fz[back] + fz[front]);
        }
      }
    }
  }
}

}  // namespace flip
