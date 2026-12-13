#include "flip/simulation.hpp"
#include "sim/sampling.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <omp.h>
#include <ranges>
#include <stdexcept>
#include <utility>

namespace flip {
namespace {
void transfer_component(Field3D &face, Field3D &weight, const Particles &particles,
                        const std::vector<float> &velocities, std::array<float, 3> offset) {
    struct FaceSum { float velocity, weight; };
    std::vector<FaceSum> packed(face.values.size());
    const int row = face.lattice.nx, plane = row * face.lattice.ny;
    const float origin_x = face.lattice.origin[0] / MacGrid::spacing;
    constexpr std::size_t block_size = 64;
    for (std::size_t first = 0; first < particles.size(); first += block_size) {
        const auto count = std::min(block_size, particles.size() - first);
        std::array<int, block_size> bases;
        std::array<float, block_size> fractions_x, fractions_y, fractions_z;
        // Build each stencil independently. Keep the subsequent accumulation in particle order.
#pragma omp simd
        for (std::size_t i = 0; i < count; ++i) {
            // Form the world-grid coordinate before translating to the local
            // array so both domains use the unsplit interpolation weights.
            const auto [ix, tx] = sim::clamped_axis(
                particles.x[first + i] / MacGrid::spacing - offset[0] - origin_x, face.lattice.nx);
            const auto [iy, ty] = sim::clamped_axis(
                particles.y[first + i] / MacGrid::spacing - offset[1], face.lattice.ny);
            const auto [iz, tz] = sim::clamped_axis(
                particles.z[first + i] / MacGrid::spacing - offset[2], face.lattice.nz);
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
} // namespace

void MacGrid::clear() {
    for (auto *faces : {&velocity, &previous, &weight})
        for (auto *field : {&faces->u, &faces->v, &faces->w})
            std::ranges::fill(field->values, 0.0f);
    std::ranges::fill(pressure.values, 0.0f);
    std::ranges::fill(divergence.values, 0.0f);
    std::ranges::fill(cell_types, CellType::air);
}

Simulation::Simulation() { reset(); }

void Simulation::reset() { reset(initial); }

void Simulation::reset(const Scenario &scenario) {
    for (int axis = 0; axis < 3; ++axis) {
        const float origin = scenario.origin[axis], length = scenario.size[axis];
        if (!(origin >= 0 && length > 0 && origin + length <= 1) ||
            !std::isfinite(scenario.velocity[axis]) || scenario.samples[axis] < 1 ||
            scenario.samples[axis] > Scenario::max_samples)
            throw std::invalid_argument("Invalid particle block");
    }
    initial = scenario;
    particles.resize(initial.count());
    const auto [nx, ny, nz] = initial.samples;
    const auto position = [&](int axis, int index) {
        return initial.origin[axis] + (index + 0.5f) / initial.samples[axis] * initial.size[axis];
    };
    int index = 0;
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i, ++index) {
                particles.x[index] = position(0, i);
                particles.y[index] = position(1, j);
                particles.z[index] = position(2, k);
            }
    std::ranges::fill(particles.vx, initial.velocity[0]);
    std::ranges::fill(particles.vy, initial.velocity[1]);
    std::ranges::fill(particles.vz, initial.velocity[2]);
    grid.clear();
    timings = {};
}

void Simulation::step(float dt) {
    if (!std::isfinite(dt) || dt <= 0.0f)
        throw std::invalid_argument("Time step must be finite and positive");
    if (!(flip_ratio >= 0 && flip_ratio <= 1))
        throw std::invalid_argument("FLIP ratio must be between zero and one");

    double start = omp_get_wtime();
    transfer_particles_to_grid(true);
    grid.enforce_walls();
    grid.extrapolate_from_stencils();
    grid.previous.u.values = grid.velocity.u.values;
    grid.previous.v.values = grid.velocity.v.values;
    grid.previous.w.values = grid.velocity.w.values;
    timings.particle_to_grid_ms = (omp_get_wtime() - start) * 1000;

    start = omp_get_wtime();
    apply_gravity(dt);
    timings.gravity_ms = (omp_get_wtime() - start) * 1000;

    start = omp_get_wtime();
    grid.project(dt);
    timings.projection_ms = (omp_get_wtime() - start) * 1000;

    start = omp_get_wtime();
    grid.extrapolate_from_stencils();
    transfer_grid_to_particles(flip_ratio);
    timings.grid_to_particle_ms = (omp_get_wtime() - start) * 1000;

    start = omp_get_wtime();
    advect_particles(dt);
    timings.advection_ms = (omp_get_wtime() - start) * 1000;
    start = omp_get_wtime();
    collide_with_box();
    timings.collisions_ms = (omp_get_wtime() - start) * 1000;
}

void Simulation::transfer_particles_to_grid() {
    transfer_particles_to_grid(false);
}

void Simulation::transfer_particles_to_grid(bool prepare_extrapolation) {
    particles.validate();
    constexpr float largest = std::numeric_limits<float>::max();
    int invalid = 0;
    for (const auto *positions : {&particles.x, &particles.y, &particles.z}) {
#pragma omp simd reduction(| : invalid)
        for (std::size_t i = 0; i < positions->size(); ++i) {
            invalid |= static_cast<int>(!((*positions)[i] >= 0));
            invalid |= static_cast<int>(!((*positions)[i] <= 1));
        }
    }
    for (const auto *velocities : {&particles.vx, &particles.vy, &particles.vz}) {
#pragma omp simd reduction(| : invalid)
        for (std::size_t i = 0; i < velocities->size(); ++i)
            invalid |= static_cast<int>(!(std::abs((*velocities)[i]) <= largest));
    }
    if (invalid)
        throw std::invalid_argument("Transfer requires in-domain positions and finite velocities");

    scatter_particles(particles, prepare_extrapolation);
}

void Simulation::scatter_particles(const Particles &samples, bool prepare_extrapolation) {
    const auto &cells = grid.cells;
    const auto cell_index = [&](float coordinate, int axis, int count) {
        return std::clamp(static_cast<int>((coordinate - cells.origin[axis]) / cells.spacing),
                          0, count - 1);
    };
    const int workers = std::min(omp_get_max_threads(), 4);
    // Each section owns its writes and visits particles in the same order at every thread count.
#pragma omp parallel sections num_threads(workers) if (workers > 1 && samples.size() >= 1024)
    {
#pragma omp section
        transfer_component(grid.velocity.u, grid.weight.u, samples, samples.vx, sim::StaggeredFaces::x_offset);
#pragma omp section
        transfer_component(grid.velocity.v, grid.weight.v, samples, samples.vy, sim::StaggeredFaces::y_offset);
#pragma omp section
        transfer_component(grid.velocity.w, grid.weight.w, samples, samples.vz, sim::StaggeredFaces::z_offset);
#pragma omp section
        {
            std::ranges::fill(grid.cell_types, CellType::air);
            for (auto [x, y, z] : samples.positions()) {
                const auto cell = grid.pressure.index(cell_index(x, 0, cells.nx),
                                                      cell_index(y, 1, cells.ny),
                                                      cell_index(z, 2, cells.nz));
                grid.cell_types[cell] = CellType::fluid;
            }
            // The stencil depends only on cell markers, so the three face transfers can continue.
            if (prepare_extrapolation) grid.prepare_extrapolation();
        }
    }
}

Diagnostics Simulation::diagnostics() const {
    particles.validate();
    Diagnostics result;
    double max_squared = 0;
#pragma omp simd reduction(max : max_squared)
    for (std::size_t i = 0; i < particles.size(); ++i) {
        const double x = particles.vx[i], y = particles.vy[i], z = particles.vz[i];
        max_squared = std::max(max_squared, x * x + y * y + z * z);
    }
    result.max_speed = std::sqrt(max_squared);
    for (auto [i, j, k] : grid.pressure.cells()) {
        if (grid.cell_types[grid.pressure.index(i, j, k)] != CellType::fluid) continue;
        const float divergence = (grid.velocity.u(i + 1, j, k) - grid.velocity.u(i, j, k) + grid.velocity.v(i, j + 1, k) -
                                  grid.velocity.v(i, j, k) + grid.velocity.w(i, j, k + 1) - grid.velocity.w(i, j, k)) /
                                 MacGrid::spacing;
        result.max_abs_divergence = std::max(result.max_abs_divergence, std::abs(divergence));
    }
    return result;
}

void Simulation::apply_gravity(float dt) {
    // Update each interior vertical face once, even when both cells contain fluid.
    const auto &cells = grid.cells;
#pragma omp parallel for
    for (int k = 0; k < cells.nz; ++k)
        for (int j = 1; j < cells.ny; ++j)
            for (int i = 0; i < cells.nx; ++i) {
                const auto cell = grid.pressure.index(i, j, k);
                if (grid.cell_types[cell] == CellType::fluid ||
                    grid.cell_types[cell - cells.nx] == CellType::fluid)
                    grid.velocity.v(i, j, k) -= 9.81f * dt;
            }
}

void Simulation::advect_particles(float dt) {
    const auto count = particles.size();
#pragma omp parallel if (count >= 16384)
    {
        for (auto [positions, velocities] :
             {std::pair{particles.x.data(), particles.vx.data()},
              std::pair{particles.y.data(), particles.vy.data()},
              std::pair{particles.z.data(), particles.vz.data()}}) {
#pragma omp for simd nowait
            for (std::size_t i = 0; i < count; ++i)
                positions[i] += velocities[i] * dt;
        }
    }
}

void Simulation::collide_with_box() {
    constexpr float low = 0.01f, high = 0.99f, bounce = 0.35f;
    const auto collide = [](float &position, float &velocity) {
        if (position < low) {
            position = low;
            velocity = std::abs(velocity) * bounce;
        } else if (position > high) {
            position = high;
            velocity = -std::abs(velocity) * bounce;
        }
    };
    const auto count = particles.size();
#pragma omp parallel for simd if (count >= 16384)
    for (std::size_t i = 0; i < count; ++i) {
        collide(particles.x[i], particles.vx[i]);
        collide(particles.y[i], particles.vy[i]);
        collide(particles.z[i], particles.vz[i]);
    }
}

} // namespace flip
