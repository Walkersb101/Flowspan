#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <stdexcept>

#include "lbm/nested.hpp"
#include "lbm/solver.hpp"

namespace {

lbm::LbmUnits make_test_units(double dx, double dt, double nu = 0.005,
                              double cs = 0.0) {
  lbm::LbmUnits u;
  u.dx_m = dx;
  u.dt_s = dt;
  u.kinematic_viscosity_m2_s = nu;
  u.smagorinsky_cs = cs;
  return u;
}

}  // namespace

TEST_CASE("LbmSolver::rescale_dt preserves mass and physical velocity exactly",
          "[lbm]") {
  const sim::Lattice3D lat{10, 10, 6, 0.05f, {0.0f, 0.0f, 0.0f}};
  const auto units = make_test_units(0.05, 0.002, 0.005);
  lbm::LbmSolver solver(lat, units);
  for (int k = 0; k < lat.nz; ++k)
    for (int i = 0; i < lat.nx; ++i) {
      solver.set_solid(i, 0, k);
      solver.set_solid(i, lat.ny - 1, k);
    }

  for (int s = 0; s < 30; ++s) solver.step({2.0, 0.0, 0.0});

  const auto before = solver.diagnostics();
  const auto u_phys_before = solver.velocity_ms(5, 5, 3);
  REQUIRE(before.max_speed_ms > 0.01);

  // Halve dt: lattice speed halves, physical speed & mass stay identical.
  solver.rescale_dt(0.001);
  const auto after_half = solver.diagnostics();
  const auto u_phys_half = solver.velocity_ms(5, 5, 3);
  CHECK(after_half.total_mass_lb ==
        Catch::Approx(before.total_mass_lb).margin(1e-12));
  CHECK(after_half.max_speed_ms ==
        Catch::Approx(before.max_speed_ms).margin(1e-12));
  CHECK(after_half.max_speed_lb ==
        Catch::Approx(0.5 * before.max_speed_lb).margin(1e-12));
  CHECK(u_phys_half[0] == Catch::Approx(u_phys_before[0]).margin(1e-12));
  CHECK(u_phys_half[1] == Catch::Approx(u_phys_before[1]).margin(1e-12));
  CHECK(u_phys_half[2] == Catch::Approx(u_phys_before[2]).margin(1e-12));

  // Double dt back: restores original lattice speed and physical velocity.
  solver.rescale_dt(0.002);
  const auto after_back = solver.diagnostics();
  CHECK(after_back.total_mass_lb ==
        Catch::Approx(before.total_mass_lb).margin(1e-12));
  CHECK(after_back.max_speed_ms ==
        Catch::Approx(before.max_speed_ms).margin(1e-12));
  CHECK(after_back.max_speed_lb ==
        Catch::Approx(before.max_speed_lb).margin(1e-12));
}

TEST_CASE("LbmSolver::rescale_dt preserves hydrostatic rest", "[lbm]") {
  const sim::Lattice3D lat{8, 8, 8, 0.05f, {0.0f, 0.0f, 0.0f}};
  lbm::LbmSolver solver(lat, make_test_units(0.05, 0.002, 0.005));
  const double initial_mass = solver.diagnostics().total_mass_lb;

  solver.rescale_dt(0.001);
  for (int s = 0; s < 40; ++s) solver.step({0.0, 0.0, 0.0});
  solver.rescale_dt(0.002);
  for (int s = 0; s < 40; ++s) solver.step({0.0, 0.0, 0.0});

  const auto d = solver.diagnostics();
  CHECK(d.max_speed_lb < 1e-12);
  CHECK(d.total_mass_lb == Catch::Approx(initial_mass).margin(1e-12));
}

TEST_CASE("LbmSolver::rescale_dt matches un-rescaled Poiseuille physical flow",
          "[lbm]") {
  const sim::Lattice3D lat{6, 12, 6, 0.05f, {0.0f, 0.0f, 0.0f}};
  const auto units = make_test_units(0.05, 0.002, 0.005);
  auto make_channel = [&] {
    lbm::LbmSolver s(lat, units);
    for (int k = 0; k < lat.nz; ++k)
      for (int i = 0; i < lat.nx; ++i) {
        s.set_solid(i, 0, k);
        s.set_solid(i, lat.ny - 1, k);
      }
    return s;
  };

  lbm::LbmSolver ref = make_channel();
  lbm::LbmSolver adaptive = make_channel();

  // Advance both to t = 0.04 s (20 steps of 0.002 s).
  for (int s = 0; s < 20; ++s) {
    ref.step({1.5, 0.0, 0.0});
    adaptive.step({1.5, 0.0, 0.0});
  }

  // Halve dt on adaptive, then advance both to t = 0.08 s (20 coarse vs 40
  // fine).
  adaptive.rescale_dt(0.001);
  for (int s = 0; s < 20; ++s) ref.step({1.5, 0.0, 0.0});
  for (int s = 0; s < 40; ++s) adaptive.step({1.5, 0.0, 0.0});

  const double ref_center = ref.velocity_ms(3, 6, 3)[0];
  const double adp_center = adaptive.velocity_ms(3, 6, 3)[0];
  REQUIRE(ref_center > 0.02);
  // Weakly compressible acoustic error between dt and dt/2 is O(Ma^2) < 1%.
  CHECK(std::abs(adp_center - ref_center) / ref_center < 0.01);
}

TEST_CASE(
    "LbmNestedGrid::rescale_dt preserves fields and stays stable under LES",
    "[lbm]") {
  const sim::Lattice3D lat{16, 12, 10, 0.05f, {0.0f, 0.0f, 0.0f}};
  lbm::LbmNestedGrid grid(lat, make_test_units(0.05, 0.002, 0.005, 0.15));
  grid.add_refinement_region({0.25f, 0.15f, 0.15f}, {0.55f, 0.45f, 0.35f}, 2,
                             1);
  grid.set_solid_box({0.35f, 0.25f, 0.20f}, {0.45f, 0.35f, 0.30f});

  for (int s = 0; s < 15; ++s) grid.step({2.0, 0.0, 0.0});
  const auto before = grid.diagnostics();

  grid.rescale_dt(0.001);
  const auto after = grid.diagnostics();
  CHECK(after.max_speed_ms == Catch::Approx(before.max_speed_ms).margin(1e-11));
  CHECK(after.max_speed_lb ==
        Catch::Approx(0.5 * before.max_speed_lb).margin(1e-11));
  CHECK(grid.level(0).units().dt_s == Catch::Approx(0.001));
  CHECK(grid.level(1).units().dt_s == Catch::Approx(0.0005));

  for (int s = 0; s < 40; ++s) grid.step({2.0, 0.0, 0.0});
  const auto end = grid.diagnostics();
  CHECK(std::isfinite(end.kinetic_energy_lb));
  CHECK(end.max_speed_lb * std::sqrt(lbm::inv_cs_squared) < 0.25);
}

TEST_CASE("LbmSolver::rescale_dt rejects invalid dt without mutating state",
          "[lbm]") {
  const sim::Lattice3D lat{6, 6, 6, 0.05f, {0.0f, 0.0f, 0.0f}};
  lbm::LbmSolver solver(lat, make_test_units(0.05, 0.002, 0.002));
  const double orig_dt = solver.units().dt_s;

  CHECK_THROWS_AS(solver.rescale_dt(0.0), std::invalid_argument);
  CHECK_THROWS_AS(solver.rescale_dt(-0.001), std::invalid_argument);
  // Extremely tiny dt pushes tau_plus <= 0.505.
  CHECK_THROWS_AS(solver.rescale_dt(1.0e-7), std::invalid_argument);
  CHECK(solver.units().dt_s == Catch::Approx(orig_dt));
}
