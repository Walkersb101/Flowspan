#include <omp.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "flip/parallel.hpp"
#include "flip/simulation.hpp"
#include "sim/sampling.hpp"

namespace flip {
namespace {
void transfer_component(Field3D &face, Field3D &weight,
                        const Particles &particles,
                        const std::vector<float> &velocities,
                        std::array<float, 3> offset) {
  struct FaceSum {
    float velocity, weight;
  };
  std::vector<FaceSum> packed(face.values.size());
  const int row = face.lattice.nx, plane = row * face.lattice.ny;
  const float h = face.lattice.spacing;
  const float origin_x = face.lattice.origin[0] / h;
  const float origin_y = face.lattice.origin[1] / h;
  const float origin_z = face.lattice.origin[2] / h;
  constexpr std::size_t block_size = 64;
  for (std::size_t first = 0; first < particles.size(); first += block_size) {
    const auto count = std::min(block_size, particles.size() - first);
    std::array<int, block_size> bases;
    std::array<float, block_size> fractions_x, fractions_y, fractions_z;
    // Build each stencil independently. Keep the subsequent accumulation in
    // particle order.
#pragma omp simd
    for (std::size_t i = 0; i < count; ++i) {
      // Form the world-grid coordinate before translating to the local
      // array so both domains use the unsplit interpolation weights.
      const auto [ix, tx] = sim::clamped_axis(
          particles.x[first + i] / h - offset[0] - origin_x, face.lattice.nx);
      const auto [iy, ty] = sim::clamped_axis(
          particles.y[first + i] / h - offset[1] - origin_y, face.lattice.ny);
      const auto [iz, tz] = sim::clamped_axis(
          particles.z[first + i] / h - offset[2] - origin_z, face.lattice.nz);
      bases[i] = ix + row * iy + plane * iz;
      fractions_x[i] = tx;
      fractions_y[i] = ty;
      fractions_z[i] = tz;
    }
    for (std::size_t i = 0; i < count; ++i) {
      const float tx = fractions_x[i], ty = fractions_y[i], tz = fractions_z[i];
      const float velocity = velocities[first + i];
      for (int k = 0; k < 2; ++k)
        for (int j = 0; j < 2; ++j) {
          const float yz = (j ? ty : 1 - ty) * (k ? tz : 1 - tz);
          const int base = bases[i] + j * row + k * plane;
          const float left = yz * (1 - tx), right = yz * tx;
          packed[base].velocity += left * velocity;
          packed[base].weight += left;
          packed[base + 1].velocity += right * velocity;
          packed[base + 1].weight += right;
        }
    }
  }

#pragma omp simd
  for (std::size_t i = 0; i < face.values.size(); ++i) {
    const float total = packed[i].weight;
    weight.values[i] = total;
    face.values[i] = packed[i].velocity / (total > 0 ? total : 1.0f);
  }
}

// APIC particle-to-grid transfer (Jiang et al. 2015, Section 5.3) for
// trilinear (linear hat) weights w_i(x_p) on staggered MAC faces:
//   (m u)_i = sum_p w_i(x_p) * (u_p + c_a . (x_i - x_p))
//   m_i     = sum_p w_i(x_p)
// with x_i - x_p = ((a - tx) * h, (b - ty) * h, (c - tz) * h) for stencil node
// (a, b, c) in {0, 1}^3. Using the clamped local fractions preserves exact
// linear momentum conservation (sum_i w_i * (x_i - x_p) = 0) at walls.
void transfer_component_apic(Field3D &face, Field3D &weight,
                             const Particles &particles,
                             const std::vector<float> &velocities,
                             const std::vector<float> &cx,
                             const std::vector<float> &cy,
                             const std::vector<float> &cz,
                             std::array<float, 3> offset) {
  struct FaceSum {
    float velocity, weight;
  };
  std::vector<FaceSum> packed(face.values.size());
  const int row = face.lattice.nx, plane = row * face.lattice.ny;
  const float h = face.lattice.spacing;
  const float origin_x = face.lattice.origin[0] / h;
  const float origin_y = face.lattice.origin[1] / h;
  const float origin_z = face.lattice.origin[2] / h;
  constexpr std::size_t block_size = 64;
  for (std::size_t first = 0; first < particles.size(); first += block_size) {
    const auto count = std::min(block_size, particles.size() - first);
    std::array<int, block_size> bases;
    std::array<float, block_size> fractions_x, fractions_y, fractions_z;
#pragma omp simd
    for (std::size_t i = 0; i < count; ++i) {
      const auto [ix, tx] = sim::clamped_axis(
          particles.x[first + i] / h - offset[0] - origin_x, face.lattice.nx);
      const auto [iy, ty] = sim::clamped_axis(
          particles.y[first + i] / h - offset[1] - origin_y, face.lattice.ny);
      const auto [iz, tz] = sim::clamped_axis(
          particles.z[first + i] / h - offset[2] - origin_z, face.lattice.nz);
      bases[i] = ix + row * iy + plane * iz;
      fractions_x[i] = tx;
      fractions_y[i] = ty;
      fractions_z[i] = tz;
    }
    for (std::size_t i = 0; i < count; ++i) {
      const float tx = fractions_x[i], ty = fractions_y[i], tz = fractions_z[i];
      const std::size_t p = first + i;
      const float velocity = velocities[p];
      const float c_x = cx[p] * h;
      const float c_y = cy[p] * h;
      const float c_z = cz[p] * h;
      const float dx0 = -tx;
      const float dx1 = 1.0f - tx;
      for (int k = 0; k < 2; ++k) {
        const float wz = k ? tz : 1.0f - tz;
        const float vz_term = c_z * (float(k) - tz);
        for (int j = 0; j < 2; ++j) {
          const float yz = (j ? ty : 1.0f - ty) * wz;
          const float vyz_term = velocity + vz_term + c_y * (float(j) - ty);
          const int base = bases[i] + j * row + k * plane;
          const float left = yz * (1.0f - tx);
          const float right = yz * tx;
          packed[base].velocity += left * (vyz_term + c_x * dx0);
          packed[base].weight += left;
          packed[base + 1].velocity += right * (vyz_term + c_x * dx1);
          packed[base + 1].weight += right;
        }
      }
    }
  }

#pragma omp simd
  for (std::size_t i = 0; i < face.values.size(); ++i) {
    const float total = packed[i].weight;
    weight.values[i] = total;
    face.values[i] = packed[i].velocity / (total > 0 ? total : 1.0f);
  }
}

void gather(const Particles &particles, std::vector<float> &velocity,
            const Field3D &current, const Field3D &previous,
            std::vector<float> &blended, float ratio,
            std::array<float, 3> offsets) {
  // Interpolation is linear. Blend contiguous faces once, then sample one field
  // per particle.
  blended.resize(current.values.size());
#pragma omp simd
  for (std::size_t i = 0; i < blended.size(); ++i)
    blended[i] = current.values[i] - ratio * previous.values[i];
  const int row = current.lattice.nx, plane = row * current.lattice.ny;
  const float h = current.lattice.spacing;
  const float origin_x = current.lattice.origin[0] / h;
  const float origin_y = current.lattice.origin[1] / h;
  const float origin_z = current.lattice.origin[2] / h;
#pragma omp parallel for simd if (particles.size() >= \
                                      parallel_particle_threshold)
  for (std::size_t index = 0; index < particles.size(); ++index) {
    const auto [i, x] = sim::clamped_axis(
        particles.x[index] / h - offsets[0] - origin_x, current.lattice.nx);
    const auto [j, y] = sim::clamped_axis(
        particles.y[index] / h - offsets[1] - origin_y, current.lattice.ny);
    const auto [k, z] = sim::clamped_axis(
        particles.z[index] / h - offsets[2] - origin_z, current.lattice.nz);
    const int offset = i + row * j + plane * k;
    const float change =
        sim::trilinear(blended.data(), offset, row, plane, x, y, z);
    velocity[index] = change + ratio * velocity[index];
  }
}

// APIC grid-to-particle transfer (Jiang et al. 2015, Section 5.3) for
// trilinear (linear hat) weights w_i(x_p) on staggered MAC faces:
//   u_p = sum_i w_i(x_p) * u_i
//   c_a = sum_i grad(w_i(x_p)) * u_i
// where N_0(t) = 1 - t, N_1(t) = t, N'_0(t) = -1, N'_1(t) = +1, and
// grad(w_i) scales by 1/h along each differentiated axis.
void gather_apic(const Particles &particles, std::vector<float> &velocity,
                 std::vector<float> &cx, std::vector<float> &cy,
                 std::vector<float> &cz, const Field3D &current,
                 std::array<float, 3> offsets) {
  const int row = current.lattice.nx, plane = row * current.lattice.ny;
  const float h = current.lattice.spacing;
  const float inv_h = 1.0f / h;
  const float origin_x = current.lattice.origin[0] / h;
  const float origin_y = current.lattice.origin[1] / h;
  const float origin_z = current.lattice.origin[2] / h;
  const float *samples = current.values.data();
#pragma omp parallel for simd if (particles.size() >= \
                                      parallel_particle_threshold)
  for (std::size_t index = 0; index < particles.size(); ++index) {
    const auto [i, tx] = sim::clamped_axis(
        particles.x[index] / h - offsets[0] - origin_x, current.lattice.nx);
    const auto [j, ty] = sim::clamped_axis(
        particles.y[index] / h - offsets[1] - origin_y, current.lattice.ny);
    const auto [k, tz] = sim::clamped_axis(
        particles.z[index] / h - offsets[2] - origin_z, current.lattice.nz);
    const int base = i + row * j + plane * k;
    const float u000 = samples[base];
    const float u100 = samples[base + 1];
    const float u010 = samples[base + row];
    const float u110 = samples[base + row + 1];
    const float u001 = samples[base + plane];
    const float u101 = samples[base + plane + 1];
    const float u011 = samples[base + plane + row];
    const float u111 = samples[base + plane + row + 1];

    const float wx0 = 1.0f - tx, wx1 = tx;
    const float wy0 = 1.0f - ty, wy1 = ty;
    const float wz0 = 1.0f - tz, wz1 = tz;

    const float u00 = wx0 * u000 + wx1 * u100;
    const float u10 = wx0 * u010 + wx1 * u110;
    const float u01 = wx0 * u001 + wx1 * u101;
    const float u11 = wx0 * u011 + wx1 * u111;

    const float u0 = wy0 * u00 + wy1 * u10;
    const float u1 = wy0 * u01 + wy1 * u11;
    velocity[index] = wz0 * u0 + wz1 * u1;

    const float du_dx0 = wy0 * (u100 - u000) + wy1 * (u110 - u010);
    const float du_dx1 = wy0 * (u101 - u001) + wy1 * (u111 - u011);
    cx[index] = (wz0 * du_dx0 + wz1 * du_dx1) * inv_h;
    cy[index] = (wz0 * (u10 - u00) + wz1 * (u11 - u01)) * inv_h;
    cz[index] = (u1 - u0) * inv_h;
  }
}
}  // namespace

void Simulation::transfer_particles_to_grid() {
  particles.validate();
  if (transfer_mode == TransferMode::apic) particles.ensure_affine_storage();
  constexpr float largest = std::numeric_limits<float>::max();
  int invalid = 0;
  const auto &cells = grid.cells;
  const std::array<const std::vector<float> *, 3> position_axes{
      &particles.x, &particles.y, &particles.z};
  const std::array<int, 3> cell_counts{cells.nx, cells.ny, cells.nz};
  for (int axis = 0; axis < 3; ++axis) {
    const float lower = cells.origin[axis];
    const float upper = lower + float(cell_counts[axis]) * cells.spacing;
    const auto &positions = *position_axes[axis];
#pragma omp simd reduction(| : invalid)
    for (std::size_t i = 0; i < positions.size(); ++i) {
      invalid |= static_cast<int>(!(positions[i] >= lower));
      invalid |= static_cast<int>(!(positions[i] <= upper));
    }
  }
  for (const auto *velocities : {&particles.vx, &particles.vy, &particles.vz}) {
#pragma omp simd reduction(| : invalid)
    for (std::size_t i = 0; i < velocities->size(); ++i)
      invalid |= static_cast<int>(!(std::abs((*velocities)[i]) <= largest));
  }
  if (transfer_mode == TransferMode::apic) {
    for (const auto *affine :
         {&particles.c_ux, &particles.c_uy, &particles.c_uz, &particles.c_vx,
          &particles.c_vy, &particles.c_vz, &particles.c_wx, &particles.c_wy,
          &particles.c_wz}) {
#pragma omp simd reduction(| : invalid)
      for (std::size_t i = 0; i < affine->size(); ++i)
        invalid |= static_cast<int>(!(std::abs((*affine)[i]) <= largest));
    }
  }
  if (invalid)
    throw std::invalid_argument(
        "Transfer requires in-domain positions and finite velocities");

  scatter_particles(particles);
}

void Simulation::scatter_particles(const Particles &samples) {
  const auto &cells = grid.cells;
  const auto cell_index = [&](float coordinate, int axis, int count) {
    return std::clamp(
        static_cast<int>((coordinate - cells.origin[axis]) / cells.spacing), 0,
        count - 1);
  };
  const bool use_apic =
      transfer_mode == TransferMode::apic && !samples.c_ux.empty();
  const int workers = std::min(omp_get_max_threads(), 4);
  // Each section owns its writes and visits particles in the same order at
  // every thread count.
#pragma omp parallel sections num_threads( \
        workers) if (workers > 1 &&        \
                         samples.size() >= parallel_scatter_threshold)
  {
#pragma omp section
    {
      if (use_apic)
        transfer_component_apic(grid.velocity.u, grid.weight.u, samples,
                                samples.vx, samples.c_ux, samples.c_uy,
                                samples.c_uz, sim::StaggeredFaces::x_offset);
      else
        transfer_component(grid.velocity.u, grid.weight.u, samples, samples.vx,
                           sim::StaggeredFaces::x_offset);
    }
#pragma omp section
    {
      if (use_apic)
        transfer_component_apic(grid.velocity.v, grid.weight.v, samples,
                                samples.vy, samples.c_vx, samples.c_vy,
                                samples.c_vz, sim::StaggeredFaces::y_offset);
      else
        transfer_component(grid.velocity.v, grid.weight.v, samples, samples.vy,
                           sim::StaggeredFaces::y_offset);
    }
#pragma omp section
    {
      if (use_apic)
        transfer_component_apic(grid.velocity.w, grid.weight.w, samples,
                                samples.vz, samples.c_wx, samples.c_wy,
                                samples.c_wz, sim::StaggeredFaces::z_offset);
      else
        transfer_component(grid.velocity.w, grid.weight.w, samples, samples.vz,
                           sim::StaggeredFaces::z_offset);
    }
#pragma omp section
    {
      std::ranges::fill(grid.cell_types, CellType::air);
      const float h = cells.spacing;
      const float radius = h;
      std::ranges::fill(grid.phi.values, 3.0f * h);
      for (auto [x, y, z] : samples.positions()) {
        const int ic = cell_index(x, 0, cells.nx);
        const int jc = cell_index(y, 1, cells.ny);
        const int kc = cell_index(z, 2, cells.nz);
        const auto cell = grid.pressure.index(ic, jc, kc);
        grid.cell_types[cell] = CellType::fluid;
        const int i_lo = std::max(0, ic - 1);
        const int i_hi = std::min(cells.nx - 1, ic + 1);
        const int j_lo = std::max(0, jc - 1);
        const int j_hi = std::min(cells.ny - 1, jc + 1);
        const int k_lo = std::max(0, kc - 1);
        const int k_hi = std::min(cells.nz - 1, kc + 1);
        for (int k = k_lo; k <= k_hi; ++k) {
          const float dz = z - (cells.origin[2] + (k + 0.5f) * h);
          const float dz2 = dz * dz;
          for (int j = j_lo; j <= j_hi; ++j) {
            const float dy = y - (cells.origin[1] + (j + 0.5f) * h);
            const float dyz2 = dy * dy + dz2;
            for (int i = i_lo; i <= i_hi; ++i) {
              const float dx = x - (cells.origin[0] + (i + 0.5f) * h);
              const float dist = std::sqrt(dx * dx + dyz2) - radius;
              float &entry = grid.phi(i, j, k);
              if (dist < entry) entry = dist;
            }
          }
        }
      }
    }
  }
}

void Simulation::transfer_grid_to_particles(float flip_ratio) {
  particles.validate();
  if (transfer_mode == TransferMode::apic) {
    particles.ensure_affine_storage();
    gather_apic(particles, particles.vx, particles.c_ux, particles.c_uy,
                particles.c_uz, grid.velocity.u, sim::StaggeredFaces::x_offset);
    gather_apic(particles, particles.vy, particles.c_vx, particles.c_vy,
                particles.c_vz, grid.velocity.v, sim::StaggeredFaces::y_offset);
    gather_apic(particles, particles.vz, particles.c_wx, particles.c_wy,
                particles.c_wz, grid.velocity.w, sim::StaggeredFaces::z_offset);
    return;
  }
  gather(particles, particles.vx, grid.velocity.u, grid.previous.u,
         blended_faces, flip_ratio, sim::StaggeredFaces::x_offset);
  gather(particles, particles.vy, grid.velocity.v, grid.previous.v,
         blended_faces, flip_ratio, sim::StaggeredFaces::y_offset);
  gather(particles, particles.vz, grid.velocity.w, grid.previous.w,
         blended_faces, flip_ratio, sim::StaggeredFaces::z_offset);
}
}  // namespace flip
