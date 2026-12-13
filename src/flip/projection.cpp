#include "free_surface_projection.hpp"

#include <algorithm>
#include <cmath>
#include <omp.h>
#include <stdexcept>

namespace flip {

void MacGrid::enforce_walls() {
    for (int k = 0; k < cells.nz; ++k) {
        for (int j = 0; j < cells.ny; ++j)
            velocity.u(0, j, k) = velocity.u(cells.nx, j, k) = 0.0f;
        for (int i = 0; i < cells.nx; ++i)
            velocity.v(i, 0, k) = velocity.v(i, cells.ny, k) = 0.0f;
    }
    for (int j = 0; j < cells.ny; ++j)
        for (int i = 0; i < cells.nx; ++i)
            velocity.w(i, j, 0) = velocity.w(i, j, cells.nz) = 0.0f;
}

void MacGrid::project(float dt) {
    if (!std::isfinite(dt) || dt <= 0.0f)
        throw std::invalid_argument("Time step must be finite and positive");

    constexpr int n = resolution;
    enforce_walls();

    using namespace free_surface;
    const auto cell_divergence = [&](int i, int j, int k) {
        return free_surface::divergence(velocity, i, j, k);
    };

    auto &active = pressure_stencils;
    for (auto &color : active) color.clear();

    // Store dt * p / h² until the solve finishes so residuals are in
    // divergence units.
    auto &p = pressure.values;
    std::ranges::fill(p, 0.0f);
    std::ranges::fill(divergence.values, 0.0f);
    float initial_residual = 0.0f;
    for (auto [i, j, k] : pressure.cells()) {
        const int cell = (k * n + j) * n + i;
        if (cell_types[cell] == CellType::air) continue;

        // The diagonal counts in-box neighbors, including air at zero pressure.
        // At walls, the center substitutes for the missing neighbor.
        const PressureStencil stencil{
            cell,
            (i > 0) + (i < n - 1) + (j > 0) + (j < n - 1) + (k > 0) + (k < n - 1),
            {i > 0 ? cell - 1 : cell, i < n - 1 ? cell + 1 : cell,
             j > 0 ? cell - n : cell, j < n - 1 ? cell + n : cell,
             k > 0 ? cell - n * n : cell, k < n - 1 ? cell + n * n : cell},
        };
        active[(i + j + k) % 2].push_back(stencil);
        const float div = cell_divergence(i, j, k);
        divergence.values[cell] = div;
        initial_residual = std::max(initial_residual, std::abs(div));
    }
    const float tolerance = std::max(absolute_tolerance, relative_tolerance * initial_residual);
    if (initial_residual <= tolerance) return;

    const int red_count = static_cast<int>(active[0].size());
    const int active_count = red_count + static_cast<int>(active[1].size());
    const auto stencil_at = [&](int index) -> const PressureStencil & {
        return index < red_count ? active[0][index] : active[1][index - red_count];
    };

    // Small free surfaces converge faster with less overrelaxation. Nearly
    // full boxes need more to damp long-wavelength pressure errors.
    const auto correction = correction_factors(active_count);
    const auto error = [&](const PressureStencil &stencil) {
        return pressure_error(p, stencil.cell, stencil.neighbors, divergence.values[stencil.cell]);
    };

    float residual = 0.0f;
    const int workers = std::min(omp_get_max_threads(), 4);
#pragma omp parallel num_threads(workers)
    {
        for (int sweep = 0; sweep < max_sweeps; ++sweep) {
            for (const auto &color : active) {
#pragma omp for schedule(static)
                for (const auto &stencil : color) {
                    p[stencil.cell] += correction[stencil.diagonal] * error(stencil);
                }
            }

            if ((sweep + 1) % residual_interval == 0) {
#pragma omp single
                residual = 0.0f;
#pragma omp for schedule(static) reduction(max : residual)
                for (int index = 0; index < active_count; ++index)
                    residual = std::max(residual, std::abs(error(stencil_at(index))));
                if (residual <= tolerance) break;
            }
        }

#pragma omp for schedule(static)
        for (int index = 0; index < active_count; ++index) {
            const auto &stencil = stencil_at(index);
            const int cell = stencil.cell;
            const int i = cell % n;
            const int j = cell / n % n;
            const int k = cell / (n * n);
            const auto &[left, right, bottom, top, back, front] = stencil.neighbors;
            // Each fluid cell updates its negative faces, and its positive
            // faces adjacent to air. This gives every face a single writer.
            if (left != cell) velocity.u(i, j, k) -= spacing * (p[cell] - p[left]);
            if (bottom != cell) velocity.v(i, j, k) -= spacing * (p[cell] - p[bottom]);
            if (back != cell) velocity.w(i, j, k) -= spacing * (p[cell] - p[back]);
            if (right != cell && cell_types[right] == CellType::air)
                velocity.u(i + 1, j, k) -= spacing * (p[right] - p[cell]);
            if (top != cell && cell_types[top] == CellType::air)
                velocity.v(i, j + 1, k) -= spacing * (p[top] - p[cell]);
            if (front != cell && cell_types[front] == CellType::air)
                velocity.w(i, j, k + 1) -= spacing * (p[front] - p[cell]);
        }

#pragma omp for schedule(static)
        for (int index = 0; index < active_count; ++index) {
            const int cell = stencil_at(index).cell;
            divergence.values[cell] = cell_divergence(cell % n, cell / n % n, cell / (n * n));
            p[cell] = (p[cell] * (spacing * spacing)) / dt;
        }
    }
}

} // namespace flip
