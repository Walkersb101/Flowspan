#include "flip/piston_projection.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace flip {

PistonProjectionResult project_piston_chamber(
    double dt, const PistonBoundary &wall, sim::StaggeredFaces &velocity,
    sim::Field3D &pressure, sim::Field3D &divergence) {
    const auto &cells = pressure.lattice;
    const int nx = cells.nx, ny = cells.ny, nz = cells.nz;
    const double h = cells.spacing;
    const double dx = (wall.outlet_position_m - wall.position_m) / nx;
    const double density = wall.density_kg_per_m3;
    if (!(dt > 0 && dx > 0 && density > 0) || !std::isfinite(dt) ||
        !std::isfinite(dx) || !std::isfinite(density) ||
        !(std::abs(wall.velocity_m_per_s) <= std::numeric_limits<float>::max()) ||
        !(std::abs(wall.outlet_pressure_pa) <= std::numeric_limits<float>::max()) ||
        &pressure == &divergence)
        throw std::invalid_argument("Invalid piston chamber boundary or timestep");

    const auto check_field = [](const sim::Field3D &f, int x, int y, int z) {
        if (f.lattice.nx != x || f.lattice.ny != y || f.lattice.nz != z ||
            f.values.size() != f.lattice.size())
            throw std::invalid_argument("Piston chamber MAC field dimensions do not match");
    };
    auto &[u, v, w] = velocity;
    check_field(u, nx + 1, ny, nz);
    check_field(v, nx, ny + 1, nz);
    check_field(w, nx, ny, nz + 1);
    check_field(divergence, nx, ny, nz);
    check_field(pressure, nx, ny, nz);

    const double axial = 1 / (dx * dx);
    const double transverse = 1 / (h * h);
    const double velocity_scale = dt / density;
    if (!(axial > 0 && velocity_scale > 0) || !std::isfinite(2 * axial) ||
        !std::isfinite(velocity_scale))
        throw std::invalid_argument("Piston chamber scales are outside the solver range");

    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            u(0, j, k) = static_cast<float>(wall.velocity_m_per_s);
    for (int k = 0; k < nz; ++k)
        for (int i = 0; i < nx; ++i)
            v(i, 0, k) = v(i, ny, k) = 0;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
            w(i, j, 0) = w(i, j, nz) = 0;

    const auto cell_divergence = [&](int i, int j, int k) {
        return (double(u(i + 1, j, k)) - u(i, j, k)) / dx +
               (double(v(i, j + 1, k)) - v(i, j, k)) / h +
               (double(w(i, j, k + 1)) - w(i, j, k)) / h;
    };

    // Solve -Laplacian(q) = -rho/dt div(u*) for q = p - p_outlet.
    // The piston and side walls already have their prescribed velocities,
    // so their pressure correction has zero normal derivative.
    const auto count = cells.size();
    const auto row = std::size_t(nx), plane = row * ny;
    std::vector<double> q(count), residual(count), direction(count), product(count);
    for (auto [i, j, k] : cells.cells()) {
        const auto c = cells.index(i, j, k);
        residual[c] = -cell_divergence(i, j, k) / velocity_scale;
    }
    direction = residual;
    const auto dot = [](const auto &a, const auto &b) {
        return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
    };
    double squared = dot(residual, residual);
    if (!std::isfinite(squared)) throw std::invalid_argument("Nonfinite chamber pressure RHS");
    const double target_squared = squared * 1e-20;
    const std::size_t max_iterations = 4 * std::min<std::size_t>(count, 1024);
    for (std::size_t iter = 0; iter < max_iterations && squared > target_squared; ++iter) {
        for (auto [i, j, k] : cells.cells()) {
            const auto c = cells.index(i, j, k);
            const double pc = direction[c];
            double value = 0;
            if (i > 0) value += axial * (pc - direction[c - 1]);
            // The last center is only dx/2 from the zero Dirichlet trace.
            value += i + 1 < nx ? axial * (pc - direction[c + 1]) : 2 * axial * pc;
            if (j > 0) value += transverse * (pc - direction[c - row]);
            if (j + 1 < ny) value += transverse * (pc - direction[c + row]);
            if (k > 0) value += transverse * (pc - direction[c - plane]);
            if (k + 1 < nz) value += transverse * (pc - direction[c + plane]);
            product[c] = value;
        }
        const double curvature = dot(direction, product);
        if (!(curvature > 0) || !std::isfinite(curvature))
            throw std::runtime_error("Invalid piston chamber pressure iteration");
        const double alpha = squared / curvature;
        for (std::size_t c = 0; c < count; ++c) {
            q[c] += alpha * direction[c];
            residual[c] -= alpha * product[c];
        }
        const double next_squared = dot(residual, residual);
        if (!std::isfinite(next_squared))
            throw std::runtime_error("Nonfinite piston chamber pressure residual");
        const double beta = next_squared / squared;
        for (std::size_t c = 0; c < count; ++c)
            direction[c] = residual[c] + beta * direction[c];
        squared = next_squared;
    }
    if (squared > target_squared)
        throw std::runtime_error("Piston chamber pressure solve did not converge");

    // Each interior face is updated from its positive-side cell.
    for (auto [i, j, k] : cells.cells()) {
        const auto c = cells.index(i, j, k);
        if (i > 0) u(i, j, k) -= velocity_scale * (q[c] - q[c - 1]) / dx;
        if (j > 0) v(i, j, k) -= velocity_scale * (q[c] - q[c - row]) / h;
        if (k > 0) w(i, j, k) -= velocity_scale * (q[c] - q[c - plane]) / h;
        if (i + 1 == nx) u(nx, j, k) += velocity_scale * q[c] / (0.5 * dx);
        pressure.values[c] = q[c] + wall.outlet_pressure_pa;
    }
    for (auto [i, j, k] : cells.cells())
        divergence(i, j, k) = cell_divergence(i, j, k);

    PistonProjectionResult result{};
    const double area = h * h;
    for (int k = 0; k < nz; ++k) {
        for (int j = 0; j < ny; ++j) {
            const auto c = cells.index(0, j, k);
            // Solid-to-fluid normal is +x, and the fluid pushes the piston to -x.
            result.force_x_newtons -= (q[c] + wall.outlet_pressure_pa) * area;
            const double relative_speed = double(u(0, j, k)) - wall.velocity_m_per_s;
            result.relative_volume_flux_m3_per_s += relative_speed * area;
            result.max_relative_normal_speed_m_per_s =
                std::max(result.max_relative_normal_speed_m_per_s, std::abs(relative_speed));
        }
    }
    return result;
}

} // namespace flip
