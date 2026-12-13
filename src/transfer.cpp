#include "flip/simulation.hpp"
#include "sim/sampling.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <cstdint>

namespace flip {
namespace {
constexpr int resolution = MacGrid::resolution;
// One bit per x coordinate, including the extra face on the high wall.
using RowMask = std::bitset<resolution + 1>;
using CellRows = std::array<RowMask, resolution * resolution>;

CellRows fluid_rows(const MacGrid &grid) {
    CellRows rows;
    for (int row = 0; row < resolution * resolution; ++row) {
        const int width = grid.cells.nx;
        const auto *cells = grid.cell_types.data() + row * width;
        if constexpr (resolution < 64) {
            std::uint64_t mask = 0;
            for (int i = 0; i < width; ++i)
                mask |= std::uint64_t(cells[i] == CellType::fluid) << i;
            rows[row] = RowMask(mask);
        } else {
            for (int i = 0; i < width; ++i)
                rows[row][i] = cells[i] == CellType::fluid;
        }
    }
    return rows;
}

template <int axis>
auto sample_offsets(const Field3D &field) {
    const int row = field.lattice.nx, plane = row * field.lattice.ny;
    const std::array strides{1, row, plane};
    constexpr int first = (axis + 1) % 3, second = (axis + 2) % 3;
    const int a = strides[first], b = strides[second];
    return std::array{-1, 1, -row, row, -plane, plane, -a - b, -a + b, a - b, a + b};
}

template <int axis, class Stencils>
void build_stencils(const CellRows &cells, const Field3D &field, Stencils &stencils) {
    // Pad rows with zeros in y and z so out-of-domain samples have no set bits.
    constexpr int pitch = resolution + 3;
    std::array<RowMask, pitch * pitch> rows{};
    for (int k = 0; k < field.lattice.nz; ++k) {
        for (int j = 0; j < field.lattice.ny; ++j) {
            const int cell = k * resolution + j;
            RowMask valid = j < resolution && k < resolution ? cells[cell] : RowMask{};
            if constexpr (axis == 0) valid |= valid << 1;
            if constexpr (axis == 1)
                if (j > 0) valid |= cells[cell - 1];
            if constexpr (axis == 2)
                if (k > 0) valid |= cells[cell - resolution];
            rows[(k + 1) * pitch + j + 1] = valid;
        }
    }

    const int width = field.lattice.nx - (axis == 0);
    RowMask allowed;
    for (int i = 0; i < width; ++i) allowed.set(i);
    if constexpr (axis == 0) allowed.reset(0);
    stencils.clear();
    for (int k = (axis == 2); k < field.lattice.nz - (axis == 2); ++k) {
        for (int j = (axis == 1); j < field.lattice.ny - (axis == 1); ++j) {
            const auto *row = &rows[(k + 1) * pitch + j + 1];
            const RowMask invalid = allowed & ~row[0];
            if (invalid.none()) continue;
            // Align every sample row with the target x coordinates.
            const std::array axial{
                row[0] << 1, row[0] >> 1, row[-1], row[1], row[-pitch], row[pitch]};
            const RowMask axial_faces = invalid &
                (axial[0] | axial[1] | axial[2] | axial[3] | axial[4] | axial[5]);
            std::array<RowMask, 4> diagonal;
            if constexpr (axis == 0)
                diagonal = {row[-pitch - 1], row[pitch - 1], row[-pitch + 1], row[pitch + 1]};
            if constexpr (axis == 1)
                diagonal = {row[-pitch] << 1, row[-pitch] >> 1, row[pitch] << 1, row[pitch] >> 1};
            if constexpr (axis == 2)
                diagonal = {row[-1] << 1, row[1] << 1, row[-1] >> 1, row[1] >> 1};
            // Diagonals in the face plane are only used when there are no axial samples.
            const RowMask diagonal_faces = (invalid & ~axial_faces) &
                (diagonal[0] | diagonal[1] | diagonal[2] | diagonal[3]);
            const int base = (k * field.lattice.ny + j) * field.lattice.nx;
            const RowMask faces = axial_faces | diagonal_faces;
            const auto add_stencil = [&](int i) {
                unsigned samples = 0;
                for (unsigned sample = 0; sample < axial.size(); ++sample)
                    samples |= unsigned(axial[sample][i]) << sample;
                if (!samples)
                    for (unsigned sample = 0; sample < diagonal.size(); ++sample)
                        samples |= unsigned(diagonal[sample][i]) << (sample + axial.size());
                stencils.push_back({base + i, samples});
            };
            if constexpr (resolution < 64) {
                for (auto remaining = faces.to_ullong(); remaining; remaining &= remaining - 1)
                    add_stencil(std::countr_zero(remaining));
            } else if (faces.any()) {
                for (int i = 0; i < width; ++i)
                    if (faces[i]) add_stencil(i);
            }
        }
    }
}

template <int axis, class Stencils>
void apply_stencils(Field3D &field, const Stencils &stencils) {
    const auto offsets = sample_offsets<axis>(field);
    float *values = field.values.data();
    // Only invalid faces are written. Every sample remains read-only throughout this pass.
    for (const auto [face, samples] : stencils) {
        float sum = 0.0f;
        for (unsigned remaining = samples; remaining; remaining &= remaining - 1) {
            sum += values[face + offsets[std::countr_zero(remaining)]];
        }
        values[face] = sum / std::popcount(samples);
    }
}

void gather(const Particles &particles, std::vector<float> &velocity, const Field3D &current,
            const Field3D &previous, std::vector<float> &blended, float ratio,
            std::array<float, 3> offsets) {
    // Interpolation is linear. Blend contiguous faces once, then sample one field per particle.
    blended.resize(current.values.size());
#pragma omp simd
    for (std::size_t i = 0; i < blended.size(); ++i)
        blended[i] = current.values[i] - ratio * previous.values[i];
    const int row = current.lattice.nx, plane = row * current.lattice.ny;
    const float origin_x = current.lattice.origin[0] / MacGrid::spacing;
#pragma omp parallel for simd
    for (std::size_t index = 0; index < particles.size(); ++index) {
        const auto [i, x] = sim::clamped_axis(
            particles.x[index] / MacGrid::spacing - offsets[0] - origin_x, current.lattice.nx);
        const auto [j, y] = sim::clamped_axis(
            particles.y[index] / MacGrid::spacing - offsets[1], current.lattice.ny);
        const auto [k, z] = sim::clamped_axis(
            particles.z[index] / MacGrid::spacing - offsets[2], current.lattice.nz);
        const int offset = i + row * j + plane * k;
        const float change = sim::trilinear(blended.data(), offset, row, plane, x, y, z);
        velocity[index] = change + ratio * velocity[index];
    }
}
} // namespace

void MacGrid::extrapolate() {
    prepare_extrapolation();
    extrapolate_from_stencils();
}

void MacGrid::prepare_extrapolation() {
    const auto cells = fluid_rows(*this);
    build_stencils<0>(cells, velocity.u, extrapolation_stencils[0]);
    build_stencils<1>(cells, velocity.v, extrapolation_stencils[1]);
    build_stencils<2>(cells, velocity.w, extrapolation_stencils[2]);
}

void MacGrid::extrapolate_from_stencils() {
    apply_stencils<0>(velocity.u, extrapolation_stencils[0]);
    apply_stencils<1>(velocity.v, extrapolation_stencils[1]);
    apply_stencils<2>(velocity.w, extrapolation_stencils[2]);
}

void Simulation::transfer_grid_to_particles(float flip_ratio) {
    particles.validate();
    gather(particles, particles.vx, grid.velocity.u, grid.previous.u, blended_faces, flip_ratio, sim::StaggeredFaces::x_offset);
    gather(particles, particles.vy, grid.velocity.v, grid.previous.v, blended_faces, flip_ratio, sim::StaggeredFaces::y_offset);
    gather(particles, particles.vz, grid.velocity.w, grid.previous.w, blended_faces, flip_ratio, sim::StaggeredFaces::z_offset);
}
} // namespace flip
