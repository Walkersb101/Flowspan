#include "lbm/solver.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <stdexcept>

TEST_CASE("LbmUnits round-trips velocity and gauge pressure in SI", "[lbm]") {
  const lbm::LbmUnits units{0.05, 1e-3, 1.225, 1.5e-5};
  const std::array<double, 3> v_ms{2.5, -1.0, 0.4};
  const auto v_lb = units.to_lattice_velocity(v_ms);
  const auto recovered_v = units.to_world_velocity(v_lb);
  for (int axis = 0; axis < 3; ++axis)
    CHECK(recovered_v[axis] == Catch::Approx(v_ms[axis]).margin(1e-12));

  const double gauge_pa = 12.5;
  const double rho_lb = units.to_lattice_density(gauge_pa);
  CHECK(units.to_gauge_pressure_pa(rho_lb) ==
        Catch::Approx(gauge_pa).margin(1e-10));
}

TEST_CASE("D3Q19 TRT LBM keeps a resting enclosed box calm and conserves mass",
          "[lbm]") {
  const lbm::LbmUnits units{0.05, 1e-3, 1.225, 1e-3};
  lbm::LbmSolver solver(sim::Lattice3D(8, 8, 8, 0.05f), units);
  for (int k = 0; k < 8; ++k) {
    for (int j = 0; j < 8; ++j) {
      for (int i = 0; i < 8; ++i) {
        if (i == 0 || i == 7 || j == 0 || j == 7 || k == 0 || k == 7)
          solver.set_solid(i, j, k);
      }
    }
  }
  const auto initial = solver.diagnostics();
  for (int step = 0; step < 50; ++step) solver.step();
  const auto final_diag = solver.diagnostics();
  CHECK(final_diag.total_mass_lb ==
        Catch::Approx(initial.total_mass_lb).margin(1e-12));
  CHECK(final_diag.max_speed_ms < 1e-12);
}

TEST_CASE("D3Q19 TRT LBM matches analytical 3D Poiseuille channel parabola",
          "[lbm]") {
  // Periodic in x and z, no-slip solid walls at j = 0 and j = ny - 1.
  // With halfway bounce-back and TRT Lambda = 3/16, channel height is
  // H = (ny - 2) * dx.
  constexpr int nx = 4, ny = 12, nz = 4;
  constexpr double dx = 0.05;
  constexpr double dt = 0.005;
  constexpr double nu =
      0.02;  // tau+ = 0.5 + 3 * (0.02 * 0.005 / 0.0025) = 0.62
  const lbm::LbmUnits units{dx, dt, 1.225, nu};
  lbm::LbmSolver solver(sim::Lattice3D(nx, ny, nz, static_cast<float>(dx)),
                        units);

  for (int k = 0; k < nz; ++k) {
    for (int i = 0; i < nx; ++i) {
      solver.set_solid(i, 0, k);
      solver.set_solid(i, ny - 1, k);
    }
  }

  constexpr double gx = 0.05;  // m/s^2
  for (int step = 0; step < 1500; ++step) solver.step({gx, 0.0, 0.0});

  const double H = double(ny - 2) * dx;
  const double u_max_exact = gx * H * H / (8.0 * nu);
  double max_rel_error = 0.0;
  for (int j = 1; j < ny - 1; ++j) {
    const double y = (double(j) - 0.5) * dx;
    const double u_exact = gx / (2.0 * nu) * y * (H - y);
    const auto u_num = solver.velocity_ms(2, j, 2);
    max_rel_error =
        std::max(max_rel_error, std::abs(u_num[0] - u_exact) / u_max_exact);
    CHECK(std::abs(u_num[1]) < 1e-10);
    CHECK(std::abs(u_num[2]) < 1e-10);
  }
  CHECK(max_rel_error < 1e-2);
}

TEST_CASE("D3Q19 TRT LBM lid-driven cavity stays bounded and recirculates",
          "[lbm]") {
  constexpr int n = 12;
  constexpr double dx = 0.05;
  constexpr double dt = 0.002;
  constexpr double nu = 0.02;
  constexpr double u_lid = 0.5;  // m/s (u_lb = 0.02, Ma_lb = 0.035)
  const lbm::LbmUnits units{dx, dt, 1.225, nu};
  lbm::LbmSolver solver(sim::Lattice3D(n, n, n, static_cast<float>(dx)), units);

  for (int k = 0; k < n; ++k) {
    for (int j = 0; j < n; ++j) {
      for (int i = 0; i < n; ++i) {
        if (j == n - 1) {
          solver.set_solid(i, j, k, {u_lid, 0.0, 0.0});
        } else if (i == 0 || i == n - 1 || j == 0 || k == 0 || k == n - 1) {
          solver.set_solid(i, j, k);
        }
      }
    }
  }

  const auto initial = solver.diagnostics();
  for (int step = 0; step < 300; ++step) {
    solver.step();
    const auto d = solver.diagnostics();
    CHECK(d.max_speed_ms < 1.2 * u_lid);
    CHECK(std::isfinite(d.kinetic_energy_lb));
  }

  const auto final_diag = solver.diagnostics();
  CHECK(final_diag.total_mass_lb ==
        Catch::Approx(initial.total_mass_lb).margin(1e-10));
  // Top fluid moves with the lid (+x), bottom fluid recirculates (-x).
  CHECK(solver.velocity_ms(n / 2, n - 2, n / 2)[0] > 0.05);
  CHECK(solver.velocity_ms(n / 2, 2, n / 2)[0] < -0.005);
}

TEST_CASE("Smagorinsky LES stays finite and bounded at low viscosity",
          "[lbm]") {
  // Wind-driven channel (periodic in x) past a square bluff body at
  // nu = 5e-4 m^2/s (tau+ - 0.5 = 3 nu dt / dx^2 = 1.2e-3, near the laminar
  // stability limit).
  constexpr int nx = 24, ny = 14, nz = 10;
  constexpr double dx = 0.05;
  constexpr double dt = 0.002;
  constexpr double nu = 0.0005;
  constexpr double smagorinsky_cs = 0.15;
  constexpr double mach_limit = 0.3;
  constexpr double lattice_sound_speed = 0.57735026918962576;  // 1 / sqrt(3)
  const lbm::LbmUnits units{dx, dt, 1.225, nu, smagorinsky_cs};
  lbm::LbmSolver solver(sim::Lattice3D(nx, ny, nz, static_cast<float>(dx)),
                        units);
  for (int k = 0; k < nz; ++k) {
    for (int j = 0; j < ny; ++j) {
      for (int i = 0; i < nx; ++i) {
        const bool wall = (j == 0 || j == ny - 1 || k == 0 || k == nz - 1);
        const bool body =
            (i >= 8 && i < 11 && j >= 5 && j < 9 && k >= 3 && k < 7);
        if (wall || body) solver.set_solid(i, j, k);
      }
    }
  }

  constexpr double gx = 2.0;  // m/s^2
  const double speed_limit_ms =
      mach_limit * lattice_sound_speed * units.velocity_scale_ms();
  double max_ke_lb = 0.0;
  double ke_first_half_max = 0.0;
  constexpr int steps = 600;
  for (int step = 0; step < steps; ++step) {
    solver.step({gx, 0.0, 0.0});
    const auto d = solver.diagnostics();
    REQUIRE(std::isfinite(d.kinetic_energy_lb));
    REQUIRE(d.max_speed_ms < speed_limit_ms);
    max_ke_lb = std::max(max_ke_lb, d.kinetic_energy_lb);
    if (step < steps / 2)
      ke_first_half_max = std::max(ke_first_half_max, d.kinetic_energy_lb);
  }
  // Forced flow approaches a saturated state: no exponential growth.
  CHECK(max_ke_lb < 3.0 * ke_first_half_max + 1e-12);
  CHECK(solver.diagnostics().max_speed_ms > 0.1);
}

TEST_CASE("Smagorinsky LES leaves a resting box exactly at rest", "[lbm]") {
  const lbm::LbmUnits units{0.05, 1e-3, 1.225, 5e-4, 0.15};
  lbm::LbmSolver solver(sim::Lattice3D(8, 8, 8, 0.05f), units);
  for (int k = 0; k < 8; ++k)
    for (int j = 0; j < 8; ++j)
      for (int i = 0; i < 8; ++i)
        if (i == 0 || i == 7 || j == 0 || j == 7 || k == 0 || k == 7)
          solver.set_solid(i, j, k);
  const auto initial = solver.diagnostics();
  for (int step = 0; step < 50; ++step) solver.step();
  const auto d = solver.diagnostics();
  CHECK(d.total_mass_lb == Catch::Approx(initial.total_mass_lb).margin(1e-12));
  CHECK(d.max_speed_ms < 1e-12);
}

TEST_CASE("Smagorinsky LES rejects negative constants", "[lbm]") {
  const lbm::LbmUnits units{0.05, 1e-3, 1.225, 5e-4, -0.1};
  CHECK_THROWS_AS(lbm::LbmSolver(sim::Lattice3D(4, 4, 4, 0.05f), units),
                  std::invalid_argument);
}

TEST_CASE("LbmSolver rejects mismatched lattice spacing and units dx_m",
          "[lbm]") {
  const lbm::LbmUnits units{0.05, 1e-3, 1.225, 1e-3};
  CHECK_THROWS_AS(lbm::LbmSolver(sim::Lattice3D(4, 4, 4, 0.06f), units),
                  std::invalid_argument);
}

TEST_CASE("LbmSolver guards nonpositive lattice density in step", "[lbm]") {
  const lbm::LbmUnits units{0.05, 1e-3, 1.225, 1e-3};
  lbm::LbmSolver solver(sim::Lattice3D(4, 4, 4, 0.05f), units);
  std::array<double, lbm::d3q19_directions> zero_f{};
  solver.set_populations(1, 1, 1, zero_f, 0.0, {0.0, 0.0, 0.0});
  CHECK_THROWS_AS(solver.step(), std::runtime_error);
}
