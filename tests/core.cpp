#include "flip/parallel.hpp"
#include "flip/simulation.hpp"
#include "sim/piston.hpp"
#include "sim/sampling.hpp"
#include "sim/time_window.hpp"

#include <algorithm>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <limits>
#include <numbers>
#include <omp.h>
#include <ranges>
#include <stdexcept>
#include <tuple>

namespace {

struct ChamberErrors {
    double center_pressure = 0;
    double reconstructed_pressure = 0;
    double force = 0;
    double wall_speed = 0;
    double wall_flux = 0;
    double axial_velocity = 0;
    double divergence = 0;
};

ChamberErrors piston_cycle(int nx, int steps, bool step_average_reference) {
    // Banks et al. §8.1, with a unit span in the third dimension,
    // unit fluid density, and the unit-mass piston used to prescribe p(L,t).
    const int transverse = nx / 5;
    const sim::Lattice3D cells(nx, transverse, transverse, 1.f / transverse);
    sim::StaggeredFaces velocity(cells);
    sim::Field3D pressure(cells), divergence(cells);
    constexpr double omega = 2 * std::numbers::pi;
    constexpr double amplitude = 0.25, outlet = 1.5;
    const auto piston_speed = [](double t) { return amplitude * omega * std::cos(omega * t); };
    std::ranges::fill(velocity.u.values, float(piston_speed(0)));
    const double dt = 1.0 / steps;
    ChamberErrors errors;
    for (int step = 1; step <= steps; ++step) {
        const double t = step * dt;
        const double piston = 0.5 + amplitude * std::sin(omega * t);
        const double acceleration = -amplitude * omega * omega * std::sin(omega * t);
        const double outlet_pressure = -(1 + outlet - piston) * acceleration;
        const auto result = flip::project_piston_chamber(
            dt, {piston, piston_speed(t), outlet, outlet_pressure}, velocity, pressure, divergence);

        const double reference_acceleration = step_average_reference ?
            (piston_speed(t) - piston_speed((step - 1) * dt)) / dt : acceleration;
        const auto exact_pressure = [&](double x) {
            return outlet_pressure + (outlet - x) * reference_acceleration;
        };
        const double dx = (outlet - piston) / nx;
        for (auto [i, j, k] : cells.cells()) {
            const double p = pressure(i, j, k);
            errors.center_pressure = std::max(errors.center_pressure,
                std::abs(p - exact_pressure(piston + (i + 0.5) * dx)));
            for (double side : {0., 1.})
                errors.reconstructed_pressure = std::max(errors.reconstructed_pressure,
                    std::abs(p - exact_pressure(piston + (i + side) * dx)));
            errors.divergence = std::max(errors.divergence, std::abs(double(divergence(i, j, k))));
        }
        for (float u : velocity.u.values)
            errors.axial_velocity = std::max(errors.axial_velocity, std::abs(u - piston_speed(t)));
        errors.force = std::max(errors.force,
            std::abs(result.force_x_newtons + exact_pressure(piston)));
        errors.wall_speed = std::max(errors.wall_speed, result.max_relative_normal_speed_m_per_s);
        errors.wall_flux = std::max(errors.wall_flux, std::abs(result.relative_volume_flux_m3_per_s));
    }
    return errors;
}

} // namespace

TEST_CASE("Prescribed piston pressure and force converge under refinement", "[piston][projection]") {
    // Separate spatial reconstruction from the first-order velocity difference.
    const auto coarse = piston_cycle(10, 80, true);
    const auto medium = piston_cycle(20, 80, true);
    const auto fine = piston_cycle(40, 80, true);
    for (const auto &errors : {coarse, medium, fine}) {
        CHECK(errors.center_pressure < 2e-5);
        CHECK(errors.wall_speed < 1e-7);
        CHECK(errors.wall_flux < 1e-7);
        CHECK(errors.axial_velocity < 1e-7);
        CHECK(errors.divergence < 1e-6);
    }
    CHECK(coarse.reconstructed_pressure == Catch::Approx(2 * medium.reconstructed_pressure).epsilon(0.001));
    CHECK(medium.reconstructed_pressure == Catch::Approx(2 * fine.reconstructed_pressure).epsilon(0.001));
    CHECK(coarse.force == Catch::Approx(2 * medium.force).epsilon(0.001));
    CHECK(medium.force == Catch::Approx(2 * fine.force).epsilon(0.001));
    CHECK(fine.force < 0.16);

    const auto dt_coarse = piston_cycle(20, 40, false);
    const auto dt_medium = piston_cycle(20, 80, false);
    const auto dt_fine = piston_cycle(20, 160, false);
    CHECK(dt_coarse.center_pressure / dt_medium.center_pressure > 1.9);
    CHECK(dt_medium.center_pressure / dt_fine.center_pressure > 1.9);
    CHECK(dt_fine.center_pressure < 0.21);
    CAPTURE(dt_coarse.center_pressure, dt_medium.center_pressure, dt_fine.center_pressure);

    const auto joint_coarse = piston_cycle(10, 40, false);
    const auto joint_fine = piston_cycle(40, 160, false);
    CHECK(joint_coarse.force / dt_medium.force > 1.9);
    CHECK(dt_medium.force / joint_fine.force > 1.9);
    CHECK(joint_fine.force < 0.28);
}

TEST_CASE("The MAC chamber applies outlet pressure even at zero divergence", "[piston][projection]") {
    flip::MacGrid grid;
    const auto result = grid.project(0.01, {0.125, 0, 1.5, 3});
    CHECK(result.force_x_newtons == -3);
    CHECK(result.relative_volume_flux_m3_per_s == 0);
    CHECK(std::ranges::all_of(grid.pressure.values, [](float pressure) { return pressure == 3; }));
}

TEST_CASE("The chamber projection removes an imposed three-dimensional pressure gradient",
          "[piston][projection]") {
    const sim::Lattice3D cells(4, 3, 2, 0.25f);
    sim::StaggeredFaces velocity(cells);
    sim::Field3D pressure(cells), divergence(cells);
    const auto q = [](int i, int j, int k) { return 1 + i + 2 * j + 3 * k; };
    auto &[u, v, w] = velocity;
    for (auto [i, j, k] : cells.cells()) {
        // Add dt/rho * grad(q) to a uniform 0.5 m/s axial flow.
        u(i, j, k) = i == 0 ? -1 : 0.75f;
        if (i == 3) u(4, j, k) = 0.5f - 0.5f * q(i, j, k);
        if (j > 0) v(i, j, k) = 0.5f;
        if (k > 0) w(i, j, k) = 0.75f;
    }
    const auto result = flip::project_piston_chamber(
        0.125, {0.25, 0.5, 1.25, 3, 2}, velocity, pressure, divergence);
    using Catch::Matchers::WithinAbs;
    CHECK_THAT(result.force_x_newtons, WithinAbs(-2.8125, 1e-9));
    CHECK(result.max_relative_normal_speed_m_per_s == 0);
    CHECK(result.relative_volume_flux_m3_per_s == 0);
    for (auto [i, j, k] : cells.cells()) {
        CHECK_THAT(pressure(i, j, k), WithinAbs(q(i, j, k) + 3, 1e-6));
        CHECK_THAT(divergence(i, j, k), WithinAbs(0, 1e-6));
    }
    for (float speed : u.values) CHECK_THAT(speed, WithinAbs(0.5, 1e-6));
    for (float speed : v.values) CHECK_THAT(speed, WithinAbs(0, 1e-6));
    for (float speed : w.values) CHECK_THAT(speed, WithinAbs(0, 1e-6));
}

TEST_CASE("Fields use x-fastest indexing", "[grid]") {
    flip::Field3D field(2, 3, 4);
    REQUIRE(field.values.size() == 24);
    field(1, 2, 3) = 7;
    REQUIRE(field.values[23] == 7);
}

TEST_CASE("Fields reject invalid or oversized dimensions", "[grid]") {
    REQUIRE_THROWS_AS(flip::Field3D(0, 3, 4), std::invalid_argument);
    REQUIRE_THROWS_AS(
        flip::Field3D(std::numeric_limits<int>::max(), std::numeric_limits<int>::max(), 4),
        std::length_error);
}

TEST_CASE("Simulation seeds particles and a staggered grid", "[simulation]") {
    flip::Simulation simulation;
    REQUIRE(simulation.particles.size() == 32768);
    REQUIRE(simulation.grid.velocity.u.lattice.nx == 33);
    REQUIRE(simulation.grid.velocity.v.lattice.ny == 33);
    REQUIRE(simulation.grid.velocity.w.lattice.nz == 33);
}

TEST_CASE("Steps reject invalid time steps and mismatched arrays", "[simulation]") {
    flip::Simulation simulation;
    REQUIRE_THROWS_AS(simulation.step(0), std::invalid_argument);
    REQUIRE_THROWS_AS(simulation.step(-1), std::invalid_argument);
    REQUIRE_THROWS_AS(simulation.step(std::numeric_limits<float>::quiet_NaN()),
                      std::invalid_argument);
    REQUIRE_THROWS_AS(simulation.step(std::numeric_limits<float>::infinity()),
                      std::invalid_argument);
    simulation.particles.vx.pop_back();
    REQUIRE_THROWS_AS(simulation.step(0.01f), std::invalid_argument);
    REQUIRE_THROWS_AS(simulation.diagnostics(), std::invalid_argument);
}

TEST_CASE("Transfer validates the last particle in a partial SIMD batch", "[grid]") {
    flip::Simulation simulation;
    auto &p = simulation.particles;
    p.resize(65);
    p.x.back() = p.y.back() = p.z.back() = 1;
    p.vx.back() = 3;
    simulation.transfer_particles_to_grid();
    constexpr int n = flip::MacGrid::resolution;
    REQUIRE(simulation.grid.velocity.u(n, n - 1, n - 1) == 3);
    p.vx.back() = std::numeric_limits<float>::infinity();
    REQUIRE_THROWS_AS(simulation.transfer_particles_to_grid(), std::invalid_argument);
    p.vx.back() = 3;
    p.z.back() = std::numeric_limits<float>::quiet_NaN();
    REQUIRE_THROWS_AS(simulation.transfer_particles_to_grid(), std::invalid_argument);
}

TEST_CASE("Gravity updates velocity before advection", "[simulation]") {
    flip::Simulation simulation;
    simulation.particles.resize(1);
    constexpr float position = 16.25f * flip::MacGrid::spacing;
    simulation.particles.x[0] = position;
    simulation.particles.y[0] = position;
    simulation.particles.z[0] = position;
    constexpr float dt = 1.0f / 120;
    const float y0 = simulation.particles.y[0];
    simulation.step(dt);
    REQUIRE_THAT(simulation.particles.vy[0], Catch::Matchers::WithinAbs(-9.81f * dt, 1e-6));
    REQUIRE_THAT(simulation.particles.y[0], Catch::Matchers::WithinAbs(y0 - 9.81f * dt * dt, 1e-6));
}

TEST_CASE("One and four threads give identical results within box bounds",
          "[simulation][threading]") {
    flip::Simulation serial, parallel;
    constexpr float dt = 1.0f / 120;
    omp_set_dynamic(0);
    omp_set_num_threads(1);
    std::ranges::for_each(std::views::repeat(dt, 5), [&](float dt) { serial.step(dt); });
    omp_set_num_threads(4);
    std::ranges::for_each(std::views::repeat(dt, 5), [&](float dt) { parallel.step(dt); });
    REQUIRE(serial.particles.x == parallel.particles.x);
    REQUIRE(serial.particles.y == parallel.particles.y);
    REQUIRE(serial.particles.z == parallel.particles.z);
    REQUIRE(serial.particles.vx == parallel.particles.vx);
    REQUIRE(serial.particles.vy == parallel.particles.vy);
    REQUIRE(serial.particles.vz == parallel.particles.vz);
    REQUIRE(serial.grid.cell_types == parallel.grid.cell_types);
    REQUIRE(serial.grid.velocity.u.values == parallel.grid.velocity.u.values);
    REQUIRE(serial.grid.velocity.v.values == parallel.grid.velocity.v.values);
    REQUIRE(serial.grid.velocity.w.values == parallel.grid.velocity.w.values);
    REQUIRE(serial.grid.pressure.values == parallel.grid.pressure.values);
    REQUIRE(serial.grid.divergence.values == parallel.grid.divergence.values);
    REQUIRE(serial.grid.weight.u.values == parallel.grid.weight.u.values);
    REQUIRE(serial.grid.weight.v.values == parallel.grid.weight.v.values);
    REQUIRE(serial.grid.weight.w.values == parallel.grid.weight.w.values);
    for (const auto *axis : {&parallel.particles.x, &parallel.particles.y, &parallel.particles.z})
        REQUIRE(std::ranges::all_of(*axis, [](float value) {
            return std::isfinite(value) && value >= 0.01f && value <= 0.99f;
        }));
}

TEST_CASE("Reset restores particles and clears the grid", "[simulation]") {
    flip::Simulation simulation;
    const float y0 = simulation.particles.y[0];
    simulation.step(0.01f);
    simulation.grid.velocity.u.values[0] = 2;
    simulation.reset();
    REQUIRE(simulation.grid.velocity.u.values[0] == 0);
    REQUIRE(simulation.particles.y[0] == y0);
    REQUIRE(simulation.particles.vx.size() == simulation.particles.size());
}

TEST_CASE("Empty particle arrays can be stepped", "[simulation]") {
    flip::Simulation simulation;
    simulation.particles.resize(0);
    REQUIRE_NOTHROW(simulation.step(1.0f / 120));
}

TEST_CASE("Diagnostics measure particle speed and staggered grid divergence", "[diagnostics]") {
    flip::Simulation simulation;
    simulation.particles.resize(1);
    simulation.particles.vx[0] = 3;
    simulation.particles.vy[0] = 4;
    simulation.particles.vz[0] = 0;
    simulation.grid.cell_types[simulation.grid.pressure.index(0, 0, 0)] = flip::CellType::fluid;
    for (auto [i, j, k] : simulation.grid.velocity.u.cells())
        simulation.grid.velocity.u(i, j, k) = i * flip::MacGrid::spacing;
    simulation.grid.velocity.u(5, 5, 5) = -1;
    const auto diagnostics = simulation.diagnostics();
    REQUIRE_THAT(diagnostics.max_speed, Catch::Matchers::WithinAbs(5, 1e-6));
    REQUIRE_THAT(diagnostics.max_abs_divergence, Catch::Matchers::WithinAbs(1, 1e-6));
    simulation.grid.velocity.u(1, 0, 0) = -1;
    REQUIRE(simulation.diagnostics().max_abs_divergence > 1);
    simulation.particles.resize(0);
    REQUIRE(simulation.diagnostics().max_speed == 0);
}

TEST_CASE("Parallel ranges visit every element once with uneven and empty chunks", "[threading]") {
    omp_set_dynamic(0);
    for (int workers : {1, 4}) {
        omp_set_num_threads(workers);
        for (std::size_t count : {0, 1, 43}) {
            std::vector<int> visits(count);
            flip::parallel_for_each(visits, [](int &visits) { ++visits; });
            REQUIRE(std::ranges::all_of(visits, [](int visits) { return visits == 1; }));
        }
    }
}

TEST_CASE("Cell traversal visits every coordinate in storage order", "[grid]") {
    flip::Field3D field(2, 3, 4);
    std::vector<std::size_t> indices;
    for (auto [i, j, k] : field.cells())
        indices.push_back(field.index(i, j, k));
    REQUIRE(std::ranges::equal(indices, std::views::iota(std::size_t{0}, field.values.size())));
}

TEST_CASE("Reset clears stage timings", "[diagnostics]") {
    flip::Simulation simulation;
    simulation.timings.gravity_ms = 1;
    simulation.timings.advection_ms = 2;
    simulation.timings.collisions_ms = 3;
    simulation.timings.particle_to_grid_ms = 4;
    simulation.timings.projection_ms = 5;
    simulation.timings.grid_to_particle_ms = 6;
    simulation.reset();
    REQUIRE(simulation.timings.gravity_ms == 0);
    REQUIRE(simulation.timings.advection_ms == 0);
    REQUIRE(simulation.timings.collisions_ms == 0);
    REQUIRE(simulation.timings.particle_to_grid_ms == 0);
    REQUIRE(simulation.timings.projection_ms == 0);
    REQUIRE(simulation.timings.grid_to_particle_ms == 0);
    REQUIRE(simulation.diagnostics().max_abs_divergence == 0);
}

TEST_CASE("Particle transfer classifies cells and normalizes staggered face velocities",
          "[grid]") {
    flip::Simulation simulation;
    auto &p = simulation.particles;
    auto &grid = simulation.grid;
    constexpr float h = flip::MacGrid::spacing;
    p.resize(3);
    p.x = {4.25f * h, 4.75f * h, 1.0f};
    p.y = {5.5f * h, 5.5f * h, 1.0f};
    p.z = {6.5f * h, 6.5f * h, 1.0f};
    p.vx = {2, 6, 7};
    p.vy = {4, 4, 8};
    p.vz = {-2, -2, 9};
    simulation.transfer_particles_to_grid();

    REQUIRE(std::ranges::count(grid.cell_types, flip::CellType::fluid) == 2);
    REQUIRE(grid.cell_types[grid.pressure.index(4, 5, 6)] == flip::CellType::fluid);
    constexpr int last = flip::MacGrid::resolution - 1;
    REQUIRE(grid.cell_types[grid.pressure.index(last, last, last)] == flip::CellType::fluid);
    REQUIRE(grid.velocity.u(4, 5, 6) == 3);
    REQUIRE(grid.velocity.u(5, 5, 6) == 5);
    REQUIRE(grid.weight.v(4, 5, 6) == 0.75f);
    REQUIRE(grid.weight.w(4, 5, 6) == 0.75f);
    REQUIRE(grid.velocity.v(4, 5, 6) == 4);
    REQUIRE(grid.velocity.w(4, 5, 6) == -2);
    REQUIRE(grid.weight.u(last + 1, last, last) == 1);
    REQUIRE(grid.velocity.u(last + 1, last, last) == 7);

    p.resize(0);
    simulation.transfer_particles_to_grid();
    REQUIRE(std::ranges::count(grid.cell_types, flip::CellType::fluid) == 0);
    REQUIRE(grid.weight.u(last + 1, last, last) == 0);
    REQUIRE(grid.velocity.u(last + 1, last, last) == 0);
}

TEST_CASE("Pressure projection removes fluid divergence and closes the walls", "[grid]") {
    flip::MacGrid grid;
    constexpr int n = flip::MacGrid::resolution;
    constexpr float h = flip::MacGrid::spacing;
    grid.cell_types[grid.pressure.index(0, 0, 0)] = flip::CellType::fluid;
    grid.cell_types[grid.pressure.index(1, 0, 0)] = flip::CellType::fluid;
    grid.velocity.u(1, 0, 0) = 1;
    grid.velocity.u(0, 0, 0) = grid.velocity.u(n, 1, 1) = 2;
    grid.velocity.v(0, 0, 0) = grid.velocity.v(1, n, 1) = 2;
    grid.velocity.w(0, 0, 0) = grid.velocity.w(1, 1, n) = 2;

    grid.project(1.0f / 120);

    REQUIRE(grid.velocity.u(0, 0, 0) == 0);
    REQUIRE(grid.velocity.u(n, 1, 1) == 0);
    REQUIRE(grid.velocity.v(0, 0, 0) == 0);
    REQUIRE(grid.velocity.v(1, n, 1) == 0);
    REQUIRE(grid.velocity.w(0, 0, 0) == 0);
    REQUIRE(grid.velocity.w(1, 1, n) == 0);
    REQUIRE(grid.pressure(0, 0, 0) != 0);
    for (int i : {0, 1}) {
        const float divergence = (grid.velocity.u(i + 1, 0, 0) - grid.velocity.u(i, 0, 0) +
                                  grid.velocity.v(i, 1, 0) - grid.velocity.v(i, 0, 0) +
                                  grid.velocity.w(i, 0, 1) - grid.velocity.w(i, 0, 0)) / h;
        REQUIRE_THAT(divergence, Catch::Matchers::WithinAbs(0, 1e-3));
        REQUIRE_THAT(grid.divergence(i, 0, 0), Catch::Matchers::WithinAbs(divergence, 1e-6));
    }
}

TEST_CASE("Simulation projects the velocity created by converging particles", "[simulation]") {
    flip::Simulation simulation;
    auto &particles = simulation.particles;
    constexpr float h = flip::MacGrid::spacing;
    particles.resize(2);
    particles.x = {8.5f * h, 9.5f * h};
    particles.y = {8.5f * h, 8.5f * h};
    particles.z = {8.5f * h, 8.5f * h};
    particles.vx = {1, -1};
    simulation.transfer_particles_to_grid();
    REQUIRE_THAT(simulation.diagnostics().max_abs_divergence,
                 Catch::Matchers::WithinAbs(1 / h, 1e-6));

    simulation.step(1.0f / 120);

    REQUIRE_THAT(simulation.diagnostics().max_abs_divergence, Catch::Matchers::WithinAbs(0, 1e-3));
}

TEST_CASE("Grid velocities extrapolate into nearby unweighted faces", "[grid]") {
    flip::Simulation simulation;
    auto &particles = simulation.particles;
    auto &grid = simulation.grid;
    constexpr float h = flip::MacGrid::spacing;
    particles.resize(1);
    particles.x[0] = particles.y[0] = particles.z[0] = 8.5f * h;
    particles.vx[0] = 2;
    particles.vy[0] = -3;
    particles.vz[0] = 4;
    simulation.transfer_particles_to_grid();
    REQUIRE(grid.weight.u(10, 8, 8) == 0);
    REQUIRE(grid.weight.v(8, 10, 8) == 0);
    REQUIRE(grid.weight.w(8, 8, 10) == 0);

    grid.extrapolate();

    REQUIRE(grid.velocity.u(9, 8, 8) == 2);
    REQUIRE(grid.velocity.v(8, 9, 8) == -3);
    REQUIRE(grid.velocity.w(8, 8, 9) == 4);
    REQUIRE(grid.velocity.u(10, 8, 8) == 2);
    REQUIRE(grid.velocity.v(8, 10, 8) == -3);
    REQUIRE(grid.velocity.w(8, 8, 10) == 4);
    REQUIRE(grid.velocity.u(9, 9, 9) == 2);

    // The second pass uses the same neighbors with the newly projected velocities.
    grid.velocity.u(9, 8, 8) = 7;
    grid.extrapolate_from_stencils();
    REQUIRE(grid.velocity.u(9, 9, 9) == 7);

    // A new classification must discard the old surface.
    std::ranges::fill(grid.cell_types, flip::CellType::air);
    grid.velocity.u(9, 9, 9) = 0;
    grid.extrapolate();
    REQUIRE(grid.velocity.u(9, 9, 9) == 0);
}

TEST_CASE("Grid transfer blends PIC velocities with FLIP increments", "[simulation]") {
    flip::Simulation simulation;
    auto &particles = simulation.particles;
    auto &grid = simulation.grid;
    constexpr float h = flip::MacGrid::spacing;
    particles.resize(1);
    particles.x[0] = particles.y[0] = particles.z[0] = 8.5f * h;
    particles.vx[0] = 8;
    simulation.transfer_particles_to_grid();
    std::ranges::fill(grid.velocity.u.values, 3);
    std::ranges::fill(grid.previous.u.values, 2);

    SECTION("PIC replaces the particle velocity") {
        simulation.transfer_grid_to_particles(0);
        REQUIRE(particles.vx[0] == 3);
    }
    SECTION("FLIP adds the change in grid velocity") {
        simulation.transfer_grid_to_particles(1);
        REQUIRE(particles.vx[0] == 9);
    }
    SECTION("A mixed transfer interpolates between PIC and FLIP") {
        simulation.transfer_grid_to_particles(0.25f);
        REQUIRE(particles.vx[0] == 4.5f);
    }
}

TEST_CASE("Custom blocks retain their starting conditions across resets", "[simulation]") {
    flip::Simulation simulation;
    flip::Scenario block;
    block.origin = {0, 0.25f, 0.5f};
    block.size = {1, 0.5f, 0.5f};
    block.samples = {2, 1, 4};
    block.velocity = {1, -2, 3};
    simulation.reset(block);
    const auto &p = simulation.particles;
    REQUIRE(p.size() == 8);
    REQUIRE(p.x.front() == 0.25f);
    REQUIRE(p.x.back() == 0.75f);
    REQUIRE(p.y.front() == 0.5f);
    REQUIRE(p.z.back() == 0.9375f);
    simulation.step(1.f / 120);
    simulation.reset();
    REQUIRE(p.vy.back() == -2);
    REQUIRE(p.z.back() == 0.9375f);
    block.samples[0] = 0;
    REQUIRE_THROWS_AS(simulation.reset(block), std::invalid_argument);
    block.samples[0] = 2;
    block.origin[0] = 0.1f;
    REQUIRE_THROWS_AS(simulation.reset(block), std::invalid_argument);
    REQUIRE(simulation.scenario().count() == 8);
}

TEST_CASE("Staggered field geometry and sampling work on a non-cubic lattice", "[primitives]") {
    const sim::Lattice3D cells{2, 3, 4, 0.5f, {-1, 2, 3}};
    sim::StaggeredFaces faces(cells);
    REQUIRE(faces.u.values.size() == 36);
    REQUIRE(faces.v.values.size() == 32);
    REQUIRE(faces.w.values.size() == 30);
    REQUIRE(faces.u.lattice.position(2, 0, 0, sim::StaggeredFaces::x_offset) ==
            std::array{0.0f, 2.25f, 3.25f});
    REQUIRE(faces.v.lattice.position(0, 3, 0, sim::StaggeredFaces::y_offset) ==
            std::array{-0.75f, 3.5f, 3.25f});
    for (auto [i, j, k] : faces.w.cells()) faces.w(i, j, k) = i + 2 * j + 4 * k;
    const auto [k, z] = sim::clamped_axis(9.0f, faces.w.lattice.nz);
    REQUIRE(k == 3);
    REQUIRE(z == 1);
    REQUIRE(sim::trilinear(faces.w.values.data(), faces.w.index(0, 1, k), 2, 6,
                           0.5f, 0.25f, z) == 19);
}

TEST_CASE("An explicit impulse exchange conserves momentum across local step rates", "[coupling]") {
    struct Body { double mass, position, momentum; };
    struct Parcel { double mass, position, velocity; };
    Body body{2.0, 0.0, 6.0};
    std::vector<Parcel> parcels{{1.0, 0.0, 0.0}, {3.0, 0.0, 0.0}};

    // Positive impulse is momentum delivered along +x to the parcels, in kg m/s.
    // Halve the initial slip using the inverse masses of the two participants.
    const auto exchange = [](sim::TimeWindow, Body &body, std::vector<Parcel> &parcels) {
        double mass = 0;
        double momentum = 0;
        for (const auto &parcel : parcels) {
            mass += parcel.mass;
            momentum += parcel.mass * parcel.velocity;
        }
        const double slip = body.momentum / body.mass - momentum / mass;
        const double impulse = 0.5 * slip / (1 / body.mass + 1 / mass);
        body.momentum -= impulse;
        for (auto &parcel : parcels) parcel.velocity += impulse / mass;
        return true;
    };
    const auto drift_body = [](sim::TimeWindow window, Body &trial) {
        return sim::advance_window(window, 0.375, [&](double dt) {
            trial.position += dt * trial.momentum / trial.mass;
            return true;
        });
    };
    int local_steps = 0;
    const auto drift_parcels = [&](sim::TimeWindow window, std::vector<Parcel> &trial) {
        return sim::advance_window(window, 0.125, [&](double dt) {
            ++local_steps;
            for (auto &parcel : trial) parcel.position += dt * parcel.velocity;
            return true;
        });
    };

    SECTION("An accepted window drifts both representations for the full duration") {
        REQUIRE(sim::advance_coupled_window({0.75}, body, parcels, exchange,
                                            drift_body, drift_parcels));
        REQUIRE(local_steps == 6);
        REQUIRE(body.position == 1.5);
        double momentum = body.momentum;
        for (const auto &parcel : parcels) {
            REQUIRE(parcel.position == 0.375);
            momentum += parcel.mass * parcel.velocity;
        }
        REQUIRE(momentum == 6.0);
    }

    SECTION("A rejected window discards exchange and both trial advances") {
        const auto reject_after_drift = [&](sim::TimeWindow window, std::vector<Parcel> &trial) {
            drift_parcels(window, trial);
            return false;
        };
        REQUIRE_FALSE(sim::advance_coupled_window({0.75}, body, parcels, exchange,
                                                  drift_body, reject_after_drift));
        REQUIRE(local_steps == 6);
        REQUIRE(body.position == 0);
        REQUIRE(body.momentum == 6);
        for (const auto &parcel : parcels) {
            REQUIRE(parcel.position == 0);
            REQUIRE(parcel.velocity == 0);
        }
    }
}

TEST_CASE("A one-axis piston follows the constant-force trajectory", "[piston]") {
    sim::Piston piston(2.5, 0.4, -0.6);
    constexpr double force = 3.75;
    constexpr double dt = 0.013;
    double max_position_error = 0;
    double max_velocity_error = 0;
    for (int step = 1; step <= 100; ++step) {
        piston.step(dt, force);
        const double t = step * dt;
        // Closed form evaluated from the initial conditions at absolute time.
        max_position_error = std::max(max_position_error,
            std::abs(piston.position_m() - (0.4 - 0.6 * t + 0.75 * t * t)));
        max_velocity_error = std::max(max_velocity_error,
            std::abs(piston.velocity_m_per_s() - (-0.6 + 1.5 * t)));
    }
    REQUIRE(max_position_error <= 1e-12);
    REQUIRE(max_velocity_error <= 1e-12);
    REQUIRE_THROWS_AS(sim::Piston(0), std::invalid_argument);
    REQUIRE_THROWS_AS(piston.step(0, force), std::invalid_argument);
    REQUIRE_THROWS_AS(piston.step(dt, std::numeric_limits<double>::infinity()),
                      std::invalid_argument);
}

namespace {

void require_same_fluid(const flip::Simulation &actual, const flip::Simulation &expected) {
    const auto &a = actual.particles;
    const auto &b = expected.particles;
    REQUIRE(a.x == b.x);
    REQUIRE(a.y == b.y);
    REQUIRE(a.z == b.z);
    REQUIRE(a.vx == b.vx);
    REQUIRE(a.vy == b.vy);
    REQUIRE(a.vz == b.vz);
    const auto require_same_faces = [](const sim::StaggeredFaces &a, const sim::StaggeredFaces &b) {
        REQUIRE(a.u.values == b.u.values);
        REQUIRE(a.v.values == b.v.values);
        REQUIRE(a.w.values == b.w.values);
    };
    require_same_faces(actual.grid.velocity, expected.grid.velocity);
    require_same_faces(actual.grid.previous, expected.grid.previous);
    require_same_faces(actual.grid.weight, expected.grid.weight);
    REQUIRE(actual.grid.pressure.values == expected.grid.pressure.values);
    REQUIRE(actual.grid.divergence.values == expected.grid.divergence.values);
    REQUIRE(actual.grid.cell_types == expected.grid.cell_types);
    REQUIRE(actual.flip_ratio == expected.flip_ratio);
    REQUIRE(actual.scenario().origin == expected.scenario().origin);
    REQUIRE(actual.scenario().size == expected.scenario().size);
    REQUIRE(actual.scenario().samples == expected.scenario().samples);
    REQUIRE(actual.scenario().velocity == expected.scenario().velocity);
}

} // namespace

TEST_CASE("A rejected FLIP and piston window replays from the accepted boundary", "[coupling]") {
    using Windows = sim::CoupledWindows<flip::Simulation, sim::Piston, std::vector<double>>;
    const int original_threads = omp_get_max_threads();
    for (int threads : {1, 4}) {
        CAPTURE(threads);
        omp_set_num_threads(threads);
        const Windows::State initial{flip::Simulation{}, sim::Piston(2, 0.25, 0.5), {}};
        Windows replay(initial), clean(initial);
        constexpr sim::TimeWindow window{1.0 / 32};
        const auto exchange = [](sim::TimeWindow, double start, flip::Simulation &fluid,
                                 sim::Piston &, std::vector<double> &history) {
            history.push_back(start);
            fluid.flip_ratio -= 0.125f;
            return true;
        };
        int fluid_steps = 0, piston_steps = 0;
        const auto advance_fluid = [&](sim::TimeWindow w, flip::Simulation &fluid) {
            return sim::advance_window(w, 1.0 / 128, [&](double dt) {
                fluid.step(static_cast<float>(dt));
                ++fluid_steps;
                return true;
            });
        };
        const auto advance_piston = [&](sim::TimeWindow w, sim::Piston &piston) {
            return sim::advance_window(w, 1.0 / 64, [&](double dt) {
                piston.step(dt, -2);
                ++piston_steps;
                return true;
            });
        };
        const auto accept = [](const Windows::State &) { return true; };
        using Frame = std::tuple<double, double, float>;
        std::vector<Frame> replay_output, clean_output;
        const auto run = [&](Windows &driver, std::vector<Frame> &output, auto accept_trial) {
            if (!driver.advance(window, exchange, advance_fluid, advance_piston, accept_trial))
                return false;
            const auto &state = driver.accepted();
            output.emplace_back(state.time_seconds, state.second.position_m(),
                                state.first.diagnostics().max_abs_divergence);
            return true;
        };
        REQUIRE(run(replay, replay_output, accept));
        REQUIRE(run(clean, clean_output, accept));
        const auto &boundary = replay.accepted();
        const auto saved = boundary;
        REQUIRE(saved.time_seconds == window.duration_seconds);
        REQUIRE(saved.exchange_history == std::vector<double>{0});
        const auto check_trial = [&](const Windows::State &trial) {
            REQUIRE(trial.time_seconds == 2 * window.duration_seconds);
            REQUIRE(trial.exchange_history == std::vector<double>{0, window.duration_seconds});
            REQUIRE(trial.first.particles.y != saved.first.particles.y);
            REQUIRE(trial.second.position_m() != saved.second.position_m());
        };

        for (bool throw_on_trial : {false, true}) {
            fluid_steps = piston_steps = 0;
            const auto reject = [&](const Windows::State &trial) {
                check_trial(trial);
                if (throw_on_trial) throw std::runtime_error("Trial failed");
                return false;
            };
            if (throw_on_trial)
                REQUIRE_THROWS_AS(run(replay, replay_output, reject), std::runtime_error);
            else
                REQUIRE_FALSE(run(replay, replay_output, reject));
            REQUIRE(fluid_steps == 4);
            REQUIRE(piston_steps == 2);
            REQUIRE(&replay.accepted() == &boundary);
            REQUIRE(boundary.time_seconds == saved.time_seconds);
            REQUIRE(boundary.exchange_history == saved.exchange_history);
            REQUIRE(boundary.second.position_m() == saved.second.position_m());
            REQUIRE(boundary.second.velocity_m_per_s() == saved.second.velocity_m_per_s());
            REQUIRE(boundary.first.timings.gravity_ms == saved.first.timings.gravity_ms);
            REQUIRE(boundary.first.timings.advection_ms == saved.first.timings.advection_ms);
            REQUIRE(boundary.first.timings.collisions_ms == saved.first.timings.collisions_ms);
            REQUIRE(boundary.first.timings.particle_to_grid_ms ==
                    saved.first.timings.particle_to_grid_ms);
            REQUIRE(boundary.first.timings.projection_ms == saved.first.timings.projection_ms);
            REQUIRE(boundary.first.timings.grid_to_particle_ms ==
                    saved.first.timings.grid_to_particle_ms);
            REQUIRE(replay_output == clean_output);
            require_same_fluid(boundary.first, saved.first);
        }

        for (int accepted_window = 0; accepted_window < 2; ++accepted_window) {
            REQUIRE(run(replay, replay_output, accept));
            REQUIRE(run(clean, clean_output, accept));
            const auto &retried = replay.accepted();
            const auto &reference = clean.accepted();
            REQUIRE(retried.time_seconds == reference.time_seconds);
            REQUIRE(retried.exchange_history == reference.exchange_history);
            REQUIRE(retried.second.position_m() == reference.second.position_m());
            REQUIRE(retried.second.velocity_m_per_s() == reference.second.velocity_m_per_s());
            REQUIRE(replay_output == clean_output);
            require_same_fluid(retried.first, reference.first);
        }
        REQUIRE(replay.accepted().time_seconds == 3 * window.duration_seconds);
        REQUIRE(replay_output.size() == 3);
    }
    omp_set_num_threads(original_threads);
}
