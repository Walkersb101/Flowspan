#include "flip/piston_projection.hpp"

#include <algorithm>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <numbers>
#include <ranges>

#include "flip/simulation.hpp"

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
  const auto piston_speed = [](double t) {
    return amplitude * omega * std::cos(omega * t);
  };
  std::ranges::fill(velocity.u.values, float(piston_speed(0)));
  const double dt = 1.0 / steps;
  ChamberErrors errors;
  for (int step = 1; step <= steps; ++step) {
    const double t = step * dt;
    const double piston = 0.5 + amplitude * std::sin(omega * t);
    const double acceleration =
        -amplitude * omega * omega * std::sin(omega * t);
    const double outlet_pressure = -(1 + outlet - piston) * acceleration;
    const auto result = flip::project_piston_chamber(
        dt, {piston, piston_speed(t), outlet, outlet_pressure}, velocity,
        pressure, divergence);

    const double reference_acceleration =
        step_average_reference
            ? (piston_speed(t) - piston_speed((step - 1) * dt)) / dt
            : acceleration;
    const auto exact_pressure = [&](double x) {
      return outlet_pressure + (outlet - x) * reference_acceleration;
    };
    const double dx = (outlet - piston) / nx;
    for (auto [i, j, k] : cells.cells()) {
      const double p = pressure(i, j, k);
      errors.center_pressure =
          std::max(errors.center_pressure,
                   std::abs(p - exact_pressure(piston + (i + 0.5) * dx)));
      for (double side : {0., 1.})
        errors.reconstructed_pressure =
            std::max(errors.reconstructed_pressure,
                     std::abs(p - exact_pressure(piston + (i + side) * dx)));
      errors.divergence =
          std::max(errors.divergence, std::abs(double(divergence(i, j, k))));
    }
    for (float u : velocity.u.values)
      errors.axial_velocity =
          std::max(errors.axial_velocity, std::abs(u - piston_speed(t)));
    errors.force = std::max(errors.force, std::abs(result.force_x_newtons +
                                                   exact_pressure(piston)));
    errors.wall_speed =
        std::max(errors.wall_speed, result.max_relative_normal_speed_m_per_s);
    errors.wall_flux = std::max(errors.wall_flux,
                                std::abs(result.relative_volume_flux_m3_per_s));
  }
  return errors;
}

}  // namespace
TEST_CASE("Prescribed piston pressure and force converge under refinement",
          "[piston][projection]") {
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
  CHECK(coarse.reconstructed_pressure ==
        Catch::Approx(2 * medium.reconstructed_pressure).epsilon(0.001));
  CHECK(medium.reconstructed_pressure ==
        Catch::Approx(2 * fine.reconstructed_pressure).epsilon(0.001));
  CHECK(coarse.force == Catch::Approx(2 * medium.force).epsilon(0.001));
  CHECK(medium.force == Catch::Approx(2 * fine.force).epsilon(0.001));
  CHECK(fine.force < 0.16);

  const auto dt_coarse = piston_cycle(20, 40, false);
  const auto dt_medium = piston_cycle(20, 80, false);
  const auto dt_fine = piston_cycle(20, 160, false);
  CHECK(dt_coarse.center_pressure / dt_medium.center_pressure > 1.9);
  CHECK(dt_medium.center_pressure / dt_fine.center_pressure > 1.9);
  CHECK(dt_fine.center_pressure < 0.21);
  CAPTURE(dt_coarse.center_pressure, dt_medium.center_pressure,
          dt_fine.center_pressure);

  const auto joint_coarse = piston_cycle(10, 40, false);
  const auto joint_fine = piston_cycle(40, 160, false);
  CHECK(joint_coarse.force / dt_medium.force > 1.9);
  CHECK(dt_medium.force / joint_fine.force > 1.9);
  CHECK(joint_fine.force < 0.28);
}

TEST_CASE("The MAC chamber applies outlet pressure even at zero divergence",
          "[piston][projection]") {
  flip::MacGrid grid;
  sim::Field3D pressure_pa(grid.cells);
  const auto result = flip::project_piston_chamber(
      0.01, {0.125, 0, 1.5, 3}, grid.velocity, pressure_pa, grid.divergence);
  CHECK(result.force_x_newtons == -3);
  CHECK(result.relative_volume_flux_m3_per_s == 0);
  CHECK(std::ranges::all_of(pressure_pa.values,
                            [](float pressure) { return pressure == 3; }));
  CHECK(std::ranges::all_of(grid.pressure.values,
                            [](float pressure) { return pressure == 0; }));
}

TEST_CASE(
    "The chamber projection removes an imposed three-dimensional pressure "
    "gradient",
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
