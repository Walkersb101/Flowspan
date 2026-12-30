#include "flip/plic.hpp"

#include <algorithm>
#include <array>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <numbers>
#include <numeric>
#include <vector>

#include "flip/chimera.hpp"
#include "flip/multirate.hpp"
#include "flip/split.hpp"

namespace {

void apply_vertical_gravity_to_active(flip::MacGrid &grid, float g_y,
                                      float dt) {
  const auto &cells = grid.cells;
  const float impulse = g_y * dt;
  for (int k = 0; k < cells.nz; ++k) {
    for (int j = 1; j < cells.ny; ++j) {
      for (int i = 0; i < cells.nx; ++i) {
        const auto upper = cells.index(i, j, k);
        const auto lower = cells.index(i, j - 1, k);
        if (grid.cell_types[upper] == flip::CellType::fluid ||
            grid.cell_types[lower] == flip::CellType::fluid)
          grid.velocity.v(i, j, k) += impulse;
      }
    }
  }
}

double max_face_speed(const sim::StaggeredFaces &vel) {
  double best = 0.0;
  for (const auto *field : {&vel.u, &vel.v, &vel.w})
    for (float v : field->values) best = std::max(best, std::abs(double(v)));
  return best;
}

}  // namespace

TEST_CASE("3D PLIC analytic volume and alpha round-trip to 1e-12",
          "[flip][plic]") {
  constexpr double tol = 1e-12;
  const std::vector<double> volumes{1e-10, 1e-4,       0.01,       0.1,  0.25,
                                    0.499, 0.5,        0.501,      0.75, 0.9,
                                    0.99,  1.0 - 1e-4, 1.0 - 1e-10};

  std::vector<std::array<double, 3>> normals{
      {1.0, 0.0, 0.0},  {-1.0, 0.0, 0.0},  {0.0, 1.0, 0.0},   {0.0, -1.0, 0.0},
      {0.0, 0.0, 1.0},  {0.0, 0.0, -1.0},  {1.0, 1.0, 0.0},   {1.0, -2.0, 0.0},
      {0.0, 3.0, -1.0}, {1.0, 1.0, 1.0},   {-1.0, 2.0, -3.0}, {1e-8, 1e-8, 1.0},
      {1e-8, 0.3, 0.7}, {1e-12, 0.5, 0.5},
  };

  // Add 200 deterministic Fibonacci-sphere unit normals.
  constexpr int sphere_samples = 200;
  constexpr double golden_angle =
      std::numbers::pi * (3.0 - 2.2360679774997896964);
  for (int i = 0; i < sphere_samples; ++i) {
    const double y = 1.0 - 2.0 * (double(i) + 0.5) / double(sphere_samples);
    const double r = std::sqrt(std::max(0.0, 1.0 - y * y));
    const double theta = golden_angle * double(i);
    normals.push_back({r * std::cos(theta), y, r * std::sin(theta)});
  }

  for (const auto &raw_n : normals) {
    const double len = std::hypot(raw_n[0], raw_n[1], raw_n[2]);
    const std::array<double, 3> n{raw_n[0] / len, raw_n[1] / len,
                                  raw_n[2] / len};
    for (double f : volumes) {
      const double alpha = flip::plic_alpha_from_volume(n, f);
      const double recovered = flip::plic_volume_from_alpha(n, alpha);
      REQUIRE(std::abs(recovered - f) <= tol);
    }
  }
}

TEST_CASE(
    "PLIC hydrostatic pressure matches analytic g(H-y) across subcell heights",
    "[flip][plic]") {
  constexpr float h = 1.0f;
  constexpr float dt = 0.025f;
  constexpr float g = 9.81f;
  constexpr double speed_limit = 1e-4;
  constexpr double pressure_tol = 1e-3;

  // Sweep 11 subcell surface heights including cell face (1.0, 2.0), cell
  // center (1.50), and grazing offsets just above cell center (1.51, 1.65).
  for (double height :
       {1.0, 1.05, 1.25, 1.49, 1.50, 1.51, 1.65, 1.75, 1.90, 1.95, 2.00}) {
    flip::MacGrid grid(sim::Lattice3D(4, 4, 4, h));
    grid.clear();
    flip::initialize_volume_fraction(
        grid.volume_fraction, [height](double, double) { return height; });

    std::vector<flip::PlicPlane> planes;
    flip::reconstruct_plic(grid.volume_fraction, planes, grid.phi,
                           grid.cell_types);

    // Every wet cell must have phi < 0 and every air cell must have phi >= 0.
    for (std::size_t idx = 0; idx < grid.cells.size(); ++idx) {
      if (grid.cell_types[idx] == flip::CellType::fluid)
        REQUIRE(grid.phi.values[idx] < 0.0f);
      else
        REQUIRE(grid.phi.values[idx] >= 0.0f);
    }

    apply_vertical_gravity_to_active(grid, -g, dt);
    flip::project_with_plic(grid, dt, planes);

    REQUIRE(max_face_speed(grid.velocity) < speed_limit);

    // When height is in (1.5, 1.7), the top wet cell center is at 1.5 so the
    // true distance (height - 1.5) is below plic_theta_min = 0.2 and clamped.
    const double effective_height =
        (height > 1.5 && height < 1.7) ? 1.7 : height;
    for (int j = 0; j < grid.cells.ny; ++j) {
      const auto idx = grid.cells.index(1, j, 1);
      if (grid.cell_types[idx] != flip::CellType::fluid) continue;
      const double y_center = (double(j) + 0.5) * double(h);
      const double expected_pressure =
          double(g) * (effective_height - y_center);
      REQUIRE(grid.pressure(1, j, 1) ==
              Catch::Approx(expected_pressure).margin(pressure_tol));
    }
  }
}

TEST_CASE(
    "PLIC preserves near-ceiling air gap with exact hydrostatic pressure and "
    "surface phi band",
    "[flip][plic]") {
  constexpr float h = 1.0f;
  constexpr float dt = 0.05f;
  constexpr float g = 9.81f;
  constexpr int expected_wet = 48;

  flip::MacGrid grid(sim::Lattice3D(4, 4, 4, h));
  grid.clear();
  flip::initialize_volume_fraction(grid.volume_fraction, {0, 0, 0}, {4, 3, 4});

  std::vector<flip::PlicPlane> planes;
  flip::reconstruct_plic(grid.volume_fraction, planes, grid.phi,
                         grid.cell_types);

  REQUIRE(std::ranges::count(grid.cell_types, flip::CellType::fluid) ==
          expected_wet);
  // Sharp grid-aligned surface at y=3: j=2 is -0.5h, j=1 is -1.5h (inside the
  // WindWater -1.5h drag band), and j=0 is -2.5h (outside the drag band).
  REQUIRE(grid.phi(1, 2, 1) == Catch::Approx(-0.5f * h).margin(1e-5f));
  REQUIRE(grid.phi(1, 1, 1) == Catch::Approx(-1.5f * h).margin(1e-5f));
  REQUIRE(grid.phi(1, 0, 1) <= -2.0f * h);

  apply_vertical_gravity_to_active(grid, -g, dt);
  flip::project_with_plic(grid, dt, planes);

  REQUIRE(max_face_speed(grid.velocity) < 1e-4);
  REQUIRE(grid.pressure(1, 0, 1) == Catch::Approx(2.5 * g).margin(1e-3));
  REQUIRE(grid.pressure(1, 1, 1) == Catch::Approx(1.5 * g).margin(1e-3));
  REQUIRE(grid.pressure(1, 2, 1) == Catch::Approx(0.5 * g).margin(1e-3));
  REQUIRE(grid.pressure(1, 3, 1) == Catch::Approx(0.0).margin(1e-6));
}

TEST_CASE("PLIC geometry and hydrostatics are invariant across spacing scales",
          "[flip][plic]") {
  constexpr float g = 9.81f;
  constexpr float dt = 0.01f;
  for (float h : {1e-3f, 1.0f, 1e3f}) {
    flip::MacGrid grid(sim::Lattice3D(4, 4, 4, h));
    grid.clear();
    const double height = 2.35 * double(h);
    flip::initialize_volume_fraction(
        grid.volume_fraction, [height](double, double) { return height; });

    std::vector<flip::PlicPlane> planes;
    flip::reconstruct_plic(grid.volume_fraction, planes, grid.phi,
                           grid.cell_types);

    REQUIRE(std::ranges::count(grid.cell_types, flip::CellType::fluid) == 32);
    apply_vertical_gravity_to_active(grid, -g, dt);
    flip::project_with_plic(grid, dt, planes);

    REQUIRE(max_face_speed(grid.velocity) < 1e-3);
    const double expected_bottom = double(g) * (height - 0.5 * double(h));
    REQUIRE(grid.pressure(1, 0, 1) ==
            Catch::Approx(expected_bottom).epsilon(1e-3));
  }
}

TEST_CASE(
    "Conservative PLIC-VOF advection preserves total volume under translation "
    "and rotation",
    "[flip][plic]") {
  constexpr float h = 0.5f;
  constexpr double volume_tol = 1e-6;

  // 1. Rigid 3D diagonal translation inside a 12x12x12 grid (40 steps).
  {
    const sim::Lattice3D lat(12, 12, 12, h);
    flip::Field3D f(lat);
    flip::initialize_volume_fraction(f, {1.25f, 1.25f, 1.25f},
                                     {2.75f, 2.75f, 2.75f});
    sim::StaggeredFaces vel(lat);
    std::ranges::fill(vel.u.values, 0.8f);
    std::ranges::fill(vel.v.values, 0.6f);
    std::ranges::fill(vel.w.values, 0.4f);
    // Keep outer walls zero (velocity is divergence-free inside the box where
    // the liquid travels).
    for (int k = 0; k < lat.nz; ++k) {
      for (int j = 0; j < lat.ny; ++j)
        vel.u(0, j, k) = vel.u(lat.nx, j, k) = 0.0f;
      for (int i = 0; i < lat.nx; ++i)
        vel.v(i, 0, k) = vel.v(i, lat.ny, k) = 0.0f;
    }
    for (int j = 0; j < lat.ny; ++j)
      for (int i = 0; i < lat.nx; ++i)
        vel.w(i, j, 0) = vel.w(i, j, lat.nz) = 0.0f;

    double v0 = 0.0;
    for (float val : f.values) v0 += double(val);
    for (int step = 0; step < 40; ++step)
      flip::advect_volume_fraction_plic(f, vel, 0.05f, step);

    double v1 = 0.0;
    for (float val : f.values) {
      REQUIRE(val >= 0.0f);
      REQUIRE(val <= 1.0f);
      v1 += double(val);
    }
    REQUIRE(std::abs(v1 - v0) / v0 < volume_tol);
  }

  // 2. Divergence-free 2D solid-body rotation in a 16x16x4 box.
  {
    const sim::Lattice3D lat(16, 16, 4, h);
    flip::Field3D f(lat);
    flip::initialize_volume_fraction(f, {3.0f, 4.5f, 0.5f}, {4.5f, 6.0f, 1.5f});
    sim::StaggeredFaces vel(lat);
    const double cx = 0.5 * lat.nx * h;
    const double cy = 0.5 * lat.ny * h;
    constexpr double omega = 1.0;
    for (int k = 0; k < lat.nz; ++k) {
      for (int j = 0; j < lat.ny; ++j) {
        const double y = (double(j) + 0.5) * h - cy;
        for (int i = 1; i < lat.nx; ++i)
          vel.u(i, j, k) = static_cast<float>(-omega * y);
      }
      for (int j = 1; j < lat.ny; ++j) {
        for (int i = 0; i < lat.nx; ++i) {
          const double x = (double(i) + 0.5) * h - cx;
          vel.v(i, j, k) = static_cast<float>(omega * x);
        }
      }
    }

    double v0 = 0.0;
    for (float val : f.values) v0 += double(val);
    for (int step = 0; step < 30; ++step)
      flip::advect_volume_fraction_plic(f, vel, 0.1f, step);

    double v1 = 0.0;
    for (float val : f.values) {
      REQUIRE(val >= 0.0f);
      REQUIRE(val <= 1.0f);
      v1 += double(val);
    }
    REQUIRE(std::abs(v1 - v0) / v0 < volume_tol);
  }
}

TEST_CASE(
    "Divergence-free air extension preserves fluid faces and handles enclosed "
    "ceiling pockets",
    "[flip][plic]") {
  constexpr float h = 1.0f;
  constexpr float dt = 0.05f;
  constexpr double div_tol = 1e-4;

  // Enclosed 1-cell ceiling pocket: 3m pool with nonzero sloshing velocity in
  // a 4x4x4 closed box.
  flip::MacGrid grid(sim::Lattice3D(4, 4, 4, h));
  grid.clear();
  flip::initialize_volume_fraction(grid.volume_fraction, {0, 0, 0}, {4, 3, 4});
  std::vector<flip::PlicPlane> planes;
  flip::reconstruct_plic(grid.volume_fraction, planes, grid.phi,
                         grid.cell_types);

  for (int k = 0; k < 4; ++k) {
    for (int j = 0; j < 3; ++j) {
      for (int i = 1; i < 4; ++i) grid.velocity.u(i, j, k) = 0.5f;
    }
  }
  flip::project_with_plic(grid, dt, planes);

  // Snapshot all fluid-adjacent velocities before air extension.
  const auto saved_u = grid.velocity.u.values;
  const auto saved_v = grid.velocity.v.values;
  const auto saved_w = grid.velocity.w.values;

  flip::extend_air_velocity_divergence_free(grid, 2);

  // Every fluid-adjacent and wall face must be bit-for-bit unchanged.
  for (int k = 0; k < 4; ++k) {
    for (int j = 0; j < 4; ++j) {
      for (int i = 0; i <= 4; ++i) {
        const bool locked = (i == 0 || i == 4) ||
                            grid.cell_types[grid.cells.index(i, j, k)] ==
                                flip::CellType::fluid ||
                            grid.cell_types[grid.cells.index(i - 1, j, k)] ==
                                flip::CellType::fluid;
        if (locked)
          REQUIRE(grid.velocity.u(i, j, k) ==
                  saved_u[grid.velocity.u.lattice.index(i, j, k)]);
      }
    }
  }

  // Every cell in the box (both wet and the enclosed ceiling air pocket) must
  // be divergence-free.
  for (int k = 0; k < 4; ++k) {
    for (int j = 0; j < 4; ++j) {
      for (int i = 0; i < 4; ++i) {
        const double div =
            (double(grid.velocity.u(i + 1, j, k)) - grid.velocity.u(i, j, k) +
             double(grid.velocity.v(i, j + 1, k)) - grid.velocity.v(i, j, k) +
             double(grid.velocity.w(i, j, k + 1)) - grid.velocity.w(i, j, k)) /
            double(h);
        REQUIRE(std::abs(div) < div_tol);
      }
    }
  }
}

TEST_CASE("PLIC-VOF APIC dam break conserves liquid volume across CFL targets",
          "[flip][plic][apic]") {
  constexpr float h = 1.0f;
  constexpr double max_volume_loss = 1e-3;
  for (float target_cfl : {0.95f, 0.45f, 0.225f}) {
    flip::Simulation sim(sim::Lattice3D(12, 8, 4, h));
    sim.transfer_mode = flip::TransferMode::apic;
    sim.reset({{0, 0, 0}, {4, 6, 4}, {}, {8, 12, 8}});
    double v0 = 0.0;
    for (float f : sim.grid.volume_fraction.values) v0 += double(f);
    double t = 0.0;
    for (int step = 0; t < 1.5 && step < 256; ++step) {
      const float dt = std::min(sim.cfl_dt(target_cfl), float(1.5 - t));
      sim.step(dt);
      t += dt;
    }
    double v1 = 0.0;
    for (float f : sim.grid.volume_fraction.values) v1 += double(f);
    REQUIRE(std::abs(v1 - v0) / v0 < max_volume_loss);
  }
}

TEST_CASE(
    "PLIC-VOF air extrapolation preserves ballistic droplets near solid walls "
    "and handles tiny CFL",
    "[flip][plic][apic]") {
  constexpr float dt = 0.05f;
  // Isolated droplet near x=0 wall moving away at 1 m/s must not be erased by
  // wall-seeded air extrapolation (at x=0.5h the wall face u(0)=0 gives 0.5;
  // at x=1.5h all sampled faces are interior and speed stays 1.0).
  for (const auto [x_center, expected_vx] :
       {std::pair{0.5f, 0.5f}, std::pair{1.5f, 1.0f}}) {
    flip::Simulation sim(sim::Lattice3D(8, 8, 8, 1.0f));
    sim.transfer_mode = flip::TransferMode::apic;
    sim.gravity = {};
    sim.reset({{x_center - 0.125f, 3.875f, 3.875f},
               {0.25f, 0.25f, 0.25f},
               {1.0f, 0.0f, 0.0f},
               {1, 1, 1}});
    sim.step(dt);
    REQUIRE(sim.particles.vx[0] == Catch::Approx(expected_vx).margin(1e-3f));
  }

  // Tiny face CFL (1e-16) on an axis-aligned interface must not throw.
  const sim::Lattice3D lat(4, 4, 4, 1.0f);
  flip::Field3D f(lat);
  flip::initialize_volume_fraction(f, {0, 0, 0}, {2.3f, 4.0f, 4.0f});
  sim::StaggeredFaces vel(lat);
  for (int k = 0; k < 4; ++k)
    for (int j = 0; j < 4; ++j)
      for (int i = 1; i < 4; ++i) vel.u(i, j, k) = 1e-16f;
  REQUIRE_NOTHROW(flip::advect_volume_fraction_plic(f, vel, 1.0f, 0));
}

TEST_CASE(
    "PLIC-VOF conserves volume in pinched air pockets, tracks near-wall "
    "droplets, and syncs live FLIP-to-APIC switches",
    "[flip][plic][apic]") {
  // 1. Closed-box air pocket surrounded by full cells (BFS redistribution).
  {
    const sim::Lattice3D lat(7, 7, 1, 1.0f);
    flip::Field3D f(lat);
    sim::StaggeredFaces vel(lat);
    flip::initialize_volume_fraction(f, {0, 0, 0}, {7, 7, 1});
    f(3, 3, 0) = 0.49f;
    f(0, 3, 0) = f(6, 3, 0) = f(3, 0, 0) = f(3, 6, 0) = 0.0f;
    for (int face = 1; face <= 6; ++face) {
      const float inward = face <= 3 ? 1.0f : -1.0f;
      vel.u(face, 3, 0) = inward;
      vel.v(3, face, 0) = inward;
    }
    double v0 = 0.0;
    for (float val : f.values) v0 += double(val);
    flip::advect_volume_fraction_plic(f, vel, 0.25f, 0);
    double v1 = 0.0;
    for (float val : f.values) v1 += double(val);
    REQUIRE(std::abs(v1 - v0) / v0 < 1e-6);
  }

  // 2. Near-wall ballistic droplet: F must advance out of the wall cell with
  // the marker over 40 steps rather than remaining pinned to x=0.
  {
    flip::Simulation sim(sim::Lattice3D(8, 8, 8, 1.0f));
    sim.transfer_mode = flip::TransferMode::apic;
    sim.gravity = {};
    sim.reset({{0.375f, 3.875f, 3.875f},
               {0.25f, 0.25f, 0.25f},
               {1.0f, 0.0f, 0.0f},
               {1, 1, 1}});
    for (int step = 0; step < 40; ++step) sim.step(0.05f);
    const int marker_i = std::clamp(int(sim.particles.x[0]), 0, 7);
    REQUIRE(sim.particles.x[0] > 1.0f);
    REQUIRE(sim.grid.volume_fraction(marker_i, 4, 4) > 1e-4f);
  }

  // 3. Live FLIP -> APIC transfer-mode switch must resync VOF onto moved
  // markers instead of activating stale pre-motion F.
  {
    flip::Simulation sim(sim::Lattice3D(16, 8, 4, 1.0f));
    sim.transfer_mode = flip::TransferMode::flip;
    sim.gravity = {};
    sim.reset({{3.0f, 2.0f, 1.0f},
               {3.0f, 3.0f, 2.0f},
               {2.0f, 0.0f, 0.0f},
               {6, 6, 4}});
    for (int step = 0; step < 25; ++step) sim.step(0.1f);
    sim.transfer_mode = flip::TransferMode::apic;
    sim.step(0.1f);

    int markers_in_zero_f = 0;
    for (std::size_t p = 0; p < sim.particles.size(); ++p) {
      const int i = std::clamp(int(sim.particles.x[p]), 0, 15);
      const int j = std::clamp(int(sim.particles.y[p]), 0, 7);
      const int k = std::clamp(int(sim.particles.z[p]), 0, 3);
      if (sim.grid.volume_fraction(i, j, k) <= 0.0f) ++markers_in_zero_f;
    }
    REQUIRE(markers_in_zero_f == 0);
  }

  // 4. Particle-only APIC simulation (Sigma F == 0) must never synthesize VOF.
  {
    flip::Simulation sim(sim::Lattice3D(8, 8, 8, 1.0f));
    sim.transfer_mode = flip::TransferMode::apic;
    sim.gravity = {};
    sim.reset({{2.0f, 2.0f, 2.0f}, {2.0f, 2.0f, 2.0f}, {}, {4, 4, 4}});
    std::ranges::fill(sim.grid.volume_fraction.values, 0.0f);
    for (int step = 0; step < 3; ++step) sim.step(0.05f);
    double sum_f = 0.0;
    for (float val : sim.grid.volume_fraction.values) sum_f += double(val);
    REQUIRE(sum_f == 0.0);
  }

  // 5. Stationary zero-gravity FLIP -> APIC switch must preserve seeded VOF.
  {
    flip::Simulation sim(sim::Lattice3D(12, 12, 12, 1.0f));
    sim.transfer_mode = flip::TransferMode::flip;
    sim.gravity = {};
    sim.reset({{2.0f, 2.0f, 2.0f}, {6.0f, 6.0f, 3.0f}, {}, {6, 6, 4}});
    const auto seeded_f = sim.grid.volume_fraction.values;
    sim.step(0.05f);
    sim.transfer_mode = flip::TransferMode::apic;
    sim.step(0.05f);
    REQUIRE(sim.grid.volume_fraction.values == seeded_f);
  }
}

TEST_CASE(
    "Split and multirate PLIC-VOF APIC conserve volume across the seam and "
    "replay cleanly",
    "[flip][plic][split]") {
  constexpr int resolution = 8;
  constexpr float dt = 1.0f / 60.0f;

  // 1. Equal-step split APIC hydrostatic rest and seam-crossing slosh.
  {
    flip::Simulation seed(resolution);
    seed.reset({{0.0f, 0.0f, 0.0f}, {1.0f, 0.5f, 1.0f}, {}, {16, 8, 16}});

    flip::SplitSimulation split(resolution);
    split.set_transfer_mode(flip::TransferMode::apic);
    split.reset(seed.particles);
    split.initialize_volume_fraction({0.0f, 0.0f, 0.0f}, {1.0f, 0.5f, 1.0f});
    const double v0 = split.total_volume();
    for (int step = 0; step < 10; ++step) split.step(dt);
    REQUIRE(std::abs(split.total_volume() - v0) / v0 < 1e-6);
    REQUIRE(split.max_divergence() < 1e-3);
  }

  {
    flip::Simulation seed(resolution);
    seed.reset({{0.125f, 0.0f, 0.0f},
                {0.5f, 0.625f, 1.0f},
                {0.4f, 0.0f, 0.0f},
                {8, 10, 16}});

    flip::SplitSimulation split(resolution);
    split.set_transfer_mode(flip::TransferMode::apic);
    split.reset(seed.particles);
    split.initialize_volume_fraction({0.125f, 0.0f, 0.0f},
                                     {0.625f, 0.625f, 1.0f});
    const double v0 = split.total_volume();
    for (int step = 0; step < 15; ++step) split.step(dt);
    REQUIRE(std::abs(split.total_volume() - v0) / v0 < 1e-5);
    REQUIRE(split.max_divergence() < 1e-3);
  }

  // 2. Multirate 1:2 APIC window conservation + rejected-window rollback.
  {
    flip::Simulation seed(resolution);
    seed.reset({{0.125f, 0.0f, 0.0f},
                {0.625f, 0.5f, 1.0f},
                {0.25f, 0.0f, 0.0f},
                {10, 8, 16}});

    flip::MultirateSimulation multirate(resolution);
    multirate.set_transfer_mode(flip::TransferMode::apic);
    multirate.reset(seed.particles);
    multirate.initialize_volume_fraction({0.125f, 0.0f, 0.0f},
                                         {0.75f, 0.5f, 1.0f});
    const auto left_vof_before =
        multirate.domain(true).volume_fraction().values;
    const auto right_vof_before =
        multirate.domain(false).volume_fraction().values;
    const double v0 = multirate.total_volume();

    // Force rejection with an impossibly tight tolerance (1 iteration).
    const auto rejected =
        multirate.advance(1.0 / 60.0, 1.0 / 60.0, 1.0 / 120.0, 1, 1e-12);
    REQUIRE_FALSE(rejected.accepted);
    REQUIRE(multirate.domain(true).volume_fraction().values == left_vof_before);
    REQUIRE(multirate.domain(false).volume_fraction().values ==
            right_vof_before);

    // Accepted 1:2 multirate window must conserve total liquid volume.
    const auto accepted =
        multirate.advance(1.0 / 60.0, 1.0 / 60.0, 1.0 / 120.0, 48, 0.005);
    REQUIRE(accepted.accepted);
    REQUIRE(std::abs(multirate.total_volume() - v0) / v0 < 1e-5);
  }
}

TEST_CASE("Multirate PLIC refreshes both seam halos at high CFL",
          "[flip][plic][multirate]") {
  constexpr int resolution = 8;
  constexpr double window = 0.08;
  constexpr float speed = 2.0f;
  constexpr std::array<float, 3> lower{0.0625f, 0.0f, 0.125f};
  constexpr std::array<float, 3> upper{0.4375f, 0.35f, 0.75f};
  flip::Simulation seed(resolution);
  seed.reset({lower, {0.375f, 0.35f, 0.625f}, {speed, 0.0f, 0.0f}, {8, 6, 10}});

  flip::MultirateSimulation multirate(resolution);
  multirate.set_transfer_mode(flip::TransferMode::apic);
  multirate.reset(seed.particles);
  multirate.initialize_volume_fraction(lower, upper);
  const double initial = multirate.total_volume();
  const auto result = multirate.advance(window, window, window / 2, 64, 0.005);
  REQUIRE(result.accepted);
  const double drift = std::abs(multirate.total_volume() - initial) / initial;
  CAPTURE(drift, result.max_divergence);
  CHECK(drift < 1e-5);
  CHECK(multirate.domain(false).owned_volume() > 0.0);
  CHECK(result.max_divergence < 1e-3);
}

TEST_CASE(
    "Chimera counts partially covered coarse cells and retains markerless VOF",
    "[flip][plic][chimera]") {
  const auto identity = sim::RigidTransform3D::identity();
  const flip::ChimeraDomainSpec coarse{sim::Lattice3D(4, 4, 4, 0.25f), identity,
                                       1};
  // Patch boundaries split coarse cells along all three axes.
  const flip::ChimeraDomainSpec fine{
      sim::Lattice3D(2, 3, 4, 0.125f, {0.125f, 0.375f, 0.125f}), identity, 2};
  flip::ChimeraOptions opts;
  opts.transfer_mode = flip::TransferMode::apic;
  flip::ChimeraSimulation chimera(coarse, fine, opts);
  chimera.initialize_volume_fraction([](auto) { return true; });
  REQUIRE(std::ranges::all_of(chimera.domain(0).grid.volume_fraction.values,
                              [](float f) { return f == 1.0f; }));
  CHECK(chimera.total_volume_m3() == 1.0);
  chimera.step_window(0.01f);
  CHECK(chimera.total_volume_m3() == 1.0);
}

TEST_CASE(
    "Chimera PLIC-VOF APIC holds hydrostatic rest over nested 2:1 overlap",
    "[flip][plic][chimera]") {
  constexpr float height = 0.625f;
  constexpr float dt = 0.01f;
  const auto specs = flip::make_nested_chimera_specs(
      sim::Lattice3D(8, 8, 8, 0.125f), {0.25f, 0.25f, 0.25f},
      {0.75f, 0.75f, 0.75f}, 2);
  flip::ChimeraOptions opts;
  opts.transfer_mode = flip::TransferMode::apic;
  flip::ChimeraSimulation chimera(specs, opts);
  REQUIRE(chimera.domain_count() == 2);
  REQUIRE_FALSE(chimera.fringe_faces(1).empty());
  chimera.seed_local_block(0, {0.0f, 0.0f, 0.0f}, {1.0f, height, 1.0f},
                           {24, 16, 24});
  chimera.initialize_volume_fraction([](auto p) { return p[1] < height; });
  double peak_speed = 0.0;
  REQUIRE(chimera.total_volume_m3() == double(height));
  for (int step = 0; step < 12; ++step) {
    const auto stats = chimera.step_window(dt);
    CHECK(stats.converged);
    for (int d = 0; d < 2; ++d) {
      CHECK(stats.max_abs_divergence[d] < 5e-3f);
      peak_speed =
          std::max(peak_speed, max_face_speed(chimera.domain(d).grid.velocity));
    }
  }
  CAPTURE(peak_speed, chimera.total_volume_m3());
  CHECK(peak_speed < 1e-4);
  CHECK(chimera.total_volume_m3() == Catch::Approx(height).epsilon(1e-6));
  const auto point = std::array{0.46875f, 0.46875f, 0.46875f};
  CHECK(chimera.sample_world_pressure(1, point) ==
        Catch::Approx(9.81 * (height - point[1])).margin(1e-4));
}

TEST_CASE("Chimera APIC wets an abutting dry domain after open-fringe handoff",
          "[flip][plic][chimera]") {
  const auto identity = sim::RigidTransform3D::identity();
  const flip::ChimeraDomainSpec left{sim::Lattice3D(4, 8, 8, 0.125f), identity,
                                     1};
  const flip::ChimeraDomainSpec right{
      sim::Lattice3D(4, 8, 8, 0.125f, {0.5f, 0.0f, 0.0f}), identity, 2};
  flip::ChimeraOptions opts;
  opts.transfer_mode = flip::TransferMode::apic;
  opts.world_gravity = {};
  flip::ChimeraSimulation chimera(left, right, opts);
  chimera.seed_local_block(0, {0.25f, 0.25f, 0.25f}, {0.25f, 0.5f, 0.5f},
                           {8, 12, 12}, {1.0f, 0.0f, 0.0f});
  flip::initialize_volume_fraction(chimera.domain(0).grid.volume_fraction,
                                   {0.25f, 0.25f, 0.25f}, {0.5f, 0.75f, 0.75f});
  const auto &receiver = chimera.domain(1).grid.volume_fraction.values;
  REQUIRE(std::accumulate(receiver.begin(), receiver.end(), 0.0) == 0.0);
  const auto initial_markers = chimera.total_particles();
  const auto first = chimera.step_window(0.025f);
  REQUIRE(first.markers_received[1] > 0);
  const auto after_handoff = receiver;
  CHECK(std::accumulate(receiver.begin(), receiver.end(), 0.0) > 0.0);
  chimera.step_window(0.025f);
  CHECK(receiver != after_handoff);
  CHECK(std::accumulate(receiver.begin(), receiver.end(), 0.0) > 0.0);
  CHECK(chimera.total_particles() == initial_markers);
}

TEST_CASE("Chimera PLIC-VOF APIC bounds speeds in a rotated ramp",
          "[flip][plic][chimera]") {
  constexpr float dt = 0.01f;
  constexpr float h = 0.05f;
  const float angle = -std::numbers::pi_v<float> / 4.0f;
  flip::ChimeraDomainSpec bottom{sim::Lattice3D(24, 8, 8, h),
                                 sim::RigidTransform3D::identity(), 2};
  flip::ChimeraDomainSpec ramp{
      sim::Lattice3D(8, 20, 8, h),
      sim::RigidTransform3D::rotation_z(angle, {1.25f, 0.29f, 0.0f}), 1};
  flip::ChimeraOptions opts;
  opts.transfer_mode = flip::TransferMode::apic;
  flip::ChimeraSimulation chimera(bottom, ramp, opts);
  chimera.seed_local_block(1, {0.06f, 0.35f, 0.05f}, {0.28f, 0.40f, 0.30f},
                           {8, 12, 8});
  chimera.initialize_volume_fraction([&](std::array<float, 3> world_p) {
    const auto lp = ramp.transform.point_to_local(world_p);
    return lp[0] >= 0.06f && lp[0] <= 0.34f && lp[1] >= 0.35f &&
           lp[1] <= 0.75f && lp[2] >= 0.05f && lp[2] <= 0.35f;
  });
  for (int step = 0; step < 10; ++step) {
    const auto stats = chimera.step_window(dt);
    REQUIRE(stats.max_abs_divergence[0] < 5e-3f);
    REQUIRE(stats.max_abs_divergence[1] < 5e-3f);
  }
  for (std::size_t d = 0; d < chimera.domain_count(); ++d) {
    const auto diag = chimera.domain(static_cast<int>(d)).diagnostics();
    REQUIRE(std::isfinite(diag.max_speed));
    REQUIRE(diag.max_speed < 5.0f);
  }
}
