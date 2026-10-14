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
    for (int k : std::views::iota(0, side))
        for (int j : std::views::iota(0, side))
            for (int i : std::views::iota(0, side)) {
                const int p = (k * side + j) * side + i;
                particles.x[p] = 0.1f + (i + 0.5f) * 0.025f;
                particles.y[p] = 0.35f + (j + 0.5f) * 0.025f;
                particles.z[p] = 0.25f + (k + 0.5f) * 0.025f;
                particles.vx[p] = 0.15f;
                particles.vy[p] = 0.0f;
                particles.vz[p] = 0.0f;
            }
    grid.clear();
    timings = {};
}

void Simulation::step(float dt) {
    if (!std::isfinite(dt) || dt <= 0.0f)
        throw std::invalid_argument("Time step must be finite and positive");
    const auto count = particles.size();
    if (particles.y.size() != count || particles.z.size() != count ||
        particles.vx.size() != count || particles.vy.size() != count ||
        particles.vz.size() != count)
        throw std::invalid_argument("Particle component arrays must have equal lengths");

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
    Diagnostics result;
    for (auto i : std::views::iota(std::size_t{0}, particles.size()))
        result.max_speed =
            std::max(result.max_speed,
                     std::hypot(particles.vx.at(i), particles.vy.at(i), particles.vz.at(i)));
    for (int k : std::views::iota(0, MacGrid::resolution))
        for (int j : std::views::iota(0, MacGrid::resolution))
            for (int i : std::views::iota(0, MacGrid::resolution)) {
                const float divergence =
                    (grid.u(i + 1, j, k) - grid.u(i, j, k) + grid.v(i, j + 1, k) - grid.v(i, j, k) +
                     grid.w(i, j, k + 1) - grid.w(i, j, k)) /
                    MacGrid::spacing;
                result.max_abs_divergence =
                    std::max(result.max_abs_divergence, std::abs(divergence));
            }
    return result;
}

void Simulation::apply_gravity(float dt) {
    float *vy = particles.vy.data();
    const auto count = particles.size();
    parallel_for(count, [=](auto i) { vy[i] -= 9.81f * dt; });
}

void Simulation::advect_particles(float dt) {
    float *x = particles.x.data();
    float *y = particles.y.data();
    float *z = particles.z.data();
    const float *vx = particles.vx.data();
    const float *vy = particles.vy.data();
    const float *vz = particles.vz.data();
    const auto count = particles.size();
    parallel_for(count, [=](auto i) {
        x[i] += vx[i] * dt;
        y[i] += vy[i] * dt;
        z[i] += vz[i] * dt;
    });
}

void Simulation::collide_with_box() {
    constexpr float low = 0.01f, high = 0.99f, bounce = 0.35f;
    for (auto [position, velocity] : {std::pair{particles.x.data(), particles.vx.data()},
                                      std::pair{particles.y.data(), particles.vy.data()},
                                      std::pair{particles.z.data(), particles.vz.data()}}) {
        const auto count = particles.size();
        parallel_for(count, [=](auto i) {
            if (position[i] < low) {
                position[i] = low;
                velocity[i] = std::abs(velocity[i]) * bounce;
            } else if (position[i] > high) {
                position[i] = high;
                velocity[i] = -std::abs(velocity[i]) * bounce;
            }
        });
    }
}

} // namespace flip
