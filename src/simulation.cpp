#include "flip/simulation.hpp"
#include "flip/parallel.hpp"

#include <algorithm>
#include <cmath>
#include <omp.h>
#include <ranges>
#include <stdexcept>
#include <utility>

namespace flip {
namespace {
std::size_t field_size(int nx, int ny, int nz) {
    if (nx <= 0 || ny <= 0 || nz <= 0)
        throw std::invalid_argument("Field dimensions must be positive");
    std::size_t count = static_cast<std::size_t>(nx);
    const auto limit = std::vector<float>().max_size();
    for (int dimension : {ny, nz}) {
        if (count > limit / static_cast<std::size_t>(dimension))
            throw std::length_error("Field dimensions are too large");
        count *= static_cast<std::size_t>(dimension);
    }
    return count;
}
} // namespace

void Particles::resize(std::size_t count) {
    x.resize(count);
    y.resize(count);
    z.resize(count);
    vx.resize(count);
    vy.resize(count);
    vz.resize(count);
}

void Particles::validate() const {
    const auto count = size();
    if (y.size() != count || z.size() != count || vx.size() != count || vy.size() != count ||
        vz.size() != count)
        throw std::invalid_argument("Particle component arrays must have equal lengths");
}

Field3D::Field3D(int nx_, int ny_, int nz_)
    : nx(nx_), ny(ny_), nz(nz_), values(field_size(nx_, ny_, nz_)) {}

void MacGrid::clear() {
    for (Field3D *field :
         {&u, &v, &w, &pressure, &divergence, &u_previous, &v_previous, &w_previous})
        std::ranges::fill(field->values, 0.0f);
}

Simulation::Simulation() { reset(); }

void Simulation::reset() {
    constexpr int side = 20;
    particles.resize(side * side * side);
    const auto axis = std::views::iota(0, side);
    auto positions = std::views::zip(particles.x, particles.y, particles.z);
    std::ranges::transform(
        std::views::cartesian_product(axis, axis, axis), positions.begin(), [](auto cell) {
            auto [k, j, i] = cell;
            return std::tuple{0.1f + (i + 0.5f) * 0.025f, 0.35f + (j + 0.5f) * 0.025f,
                              0.25f + (k + 0.5f) * 0.025f};
        });
    std::ranges::fill(particles.vx, 0.15f);
    std::ranges::fill(particles.vy, 0.0f);
    std::ranges::fill(particles.vz, 0.0f);
    grid.clear();
    timings = {};
}

void Simulation::step(float dt) {
    if (!std::isfinite(dt) || dt <= 0.0f)
        throw std::invalid_argument("Time step must be finite and positive");
    particles.validate();

    // Implement FLIP here: particle-to-grid, save velocities, grid forces,
    // pressure projection, extrapolation, then PIC/FLIP grid-to-particle transfer.
    // shortcut: gravity acts on particles for the demo; move it to the grid for FLIP.
    double start = omp_get_wtime();
    apply_gravity(dt);
    timings.gravity_ms = (omp_get_wtime() - start) * 1000;
    start = omp_get_wtime();
    advect_particles(dt);
    timings.advection_ms = (omp_get_wtime() - start) * 1000;
    start = omp_get_wtime();
    collide_with_box();
    timings.collisions_ms = (omp_get_wtime() - start) * 1000;
}

Diagnostics Simulation::diagnostics() const {
    particles.validate();
    Diagnostics result;
    for (auto [vx, vy, vz] : std::views::zip(particles.vx, particles.vy, particles.vz))
        result.max_speed = std::max(result.max_speed, std::hypot(vx, vy, vz));
    for (auto [i, j, k] : grid.pressure.cells()) {
        const float divergence = (grid.u(i + 1, j, k) - grid.u(i, j, k) + grid.v(i, j + 1, k) -
                                  grid.v(i, j, k) + grid.w(i, j, k + 1) - grid.w(i, j, k)) /
                                 MacGrid::spacing;
        result.max_abs_divergence = std::max(result.max_abs_divergence, std::abs(divergence));
    }
    return result;
}

void Simulation::apply_gravity(float dt) {
    parallel_for_each(particles.vy, [dt](float &velocity) { velocity -= 9.81f * dt; });
}

void Simulation::advect_particles(float dt) {
    auto components = std::views::zip(particles.x, particles.y, particles.z, particles.vx,
                                      particles.vy, particles.vz);
    parallel_for_each(components, [dt](auto particle) {
        auto [x, y, z, vx, vy, vz] = particle;
        x += vx * dt;
        y += vy * dt;
        z += vz * dt;
    });
}

void Simulation::collide_with_box() {
    constexpr float low = 0.01f, high = 0.99f, bounce = 0.35f;
    for (auto axis :
         {std::views::zip(particles.x, particles.vx), std::views::zip(particles.y, particles.vy),
          std::views::zip(particles.z, particles.vz)}) {
        parallel_for_each(axis, [=](auto components) {
            auto [position, velocity] = components;
            if (position < low) {
                position = low;
                velocity = std::abs(velocity) * bounce;
            } else if (position > high) {
                position = high;
                velocity = -std::abs(velocity) * bounce;
            }
        });
    }
}

} // namespace flip
