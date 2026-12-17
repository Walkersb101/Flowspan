#include "lbm/nested.hpp"

#include <algorithm>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <stdexcept>

namespace {

inline constexpr double lattice_sound_speed = 0.57735026918962576;  // 1/sqrt(3)
inline constexpr double mach_stability_limit = 0.3;

}  // namespace

TEST_CASE("LbmNestedGrid automatically creates 2:1 step-down levels for 4:1",
          "[lbm]") {
  constexpr int nx = 24, ny = 16, nz = 16;
  constexpr float dx = 0.05f;
  constexpr double dt = 0.002;
  constexpr double rho_air = 1.225;
  constexpr double nu = 0.01;
  constexpr double cs = 0.12;
  const lbm::LbmUnits base_units{static_cast<double>(dx), dt, rho_air, nu, cs};
  lbm::LbmNestedGrid grid(sim::Lattice3D(nx, ny, nz, dx), base_units);

  REQUIRE(grid.level_count() == 1);
  CHECK(grid.level_depth(0) == 0);
  CHECK(grid.level_parent(0) == -1);

  // Requesting 4:1 must automatically create level 1 (2:1) and level 2 (4:1).
  const int finest_idx = grid.add_refinement_region(
      {0.40f, 0.25f, 0.25f}, {0.80f, 0.55f, 0.55f}, 4, /*buffer_cells=*/2);

  REQUIRE(grid.level_count() == 3);
  CHECK(finest_idx == 2);

  CHECK(grid.level_depth(1) == 1);
  CHECK(grid.level_parent(1) == 0);
  CHECK(grid.level_depth(2) == 2);
  CHECK(grid.level_parent(2) == 1);

  const auto &lat0 = grid.level(0).lattice();
  const auto &lat1 = grid.level(1).lattice();
  const auto &lat2 = grid.level(2).lattice();
  const auto &u0 = grid.level(0).units();
  const auto &u1 = grid.level(1).units();
  const auto &u2 = grid.level(2).units();

  // Verify exact dx/2, dx/4 and dt/2, dt/4 acoustic scaling.
  CHECK(lat1.spacing == Catch::Approx(lat0.spacing * 0.5f).margin(1e-7));
  CHECK(lat2.spacing == Catch::Approx(lat0.spacing * 0.25f).margin(1e-7));
  CHECK(u1.dx_m == Catch::Approx(u0.dx_m * 0.5).margin(1e-12));
  CHECK(u2.dx_m == Catch::Approx(u0.dx_m * 0.25).margin(1e-12));
  CHECK(u1.dt_s == Catch::Approx(u0.dt_s * 0.5).margin(1e-12));
  CHECK(u2.dt_s == Catch::Approx(u0.dt_s * 0.25).margin(1e-12));
  CHECK(u1.velocity_scale_ms() ==
        Catch::Approx(u0.velocity_scale_ms()).margin(1e-12));
  CHECK(u2.velocity_scale_ms() ==
        Catch::Approx(u0.velocity_scale_ms()).margin(1e-12));
  CHECK(u1.density_kg_m3 == Catch::Approx(rho_air));
  CHECK(u2.density_kg_m3 == Catch::Approx(rho_air));
  CHECK(u1.kinematic_viscosity_m2_s == Catch::Approx(nu));
  CHECK(u2.kinematic_viscosity_m2_s == Catch::Approx(nu));
  CHECK(u1.smagorinsky_cs == Catch::Approx(cs));
  CHECK(u2.smagorinsky_cs == Catch::Approx(cs));

  // Verify exact 2x2x2 parent-cell alignment at every level.
  const auto pmin1 = grid.level_parent_min(1);
  const auto pmax1 = grid.level_parent_max(1);
  CHECK(lat1.nx == 2 * (pmax1[0] - pmin1[0]));
  CHECK(lat1.ny == 2 * (pmax1[1] - pmin1[1]));
  CHECK(lat1.nz == 2 * (pmax1[2] - pmin1[2]));
  for (int axis = 0; axis < 3; ++axis) {
    CHECK(lat1.origin[axis] ==
          Catch::Approx(lat0.origin[axis] + pmin1[axis] * lat0.spacing)
              .margin(1e-6));
  }

  const auto pmin2 = grid.level_parent_min(2);
  const auto pmax2 = grid.level_parent_max(2);
  CHECK(lat2.nx == 2 * (pmax2[0] - pmin2[0]));
  CHECK(lat2.ny == 2 * (pmax2[1] - pmin2[1]));
  CHECK(lat2.nz == 2 * (pmax2[2] - pmin2[2]));
  for (int axis = 0; axis < 3; ++axis) {
    CHECK(lat2.origin[axis] ==
          Catch::Approx(lat1.origin[axis] + pmin2[axis] * lat1.spacing)
              .margin(1e-6));
  }

  // Validate invalid refinement arguments.
  CHECK_THROWS_AS(
      grid.add_refinement_region({0.4f, 0.25f, 0.25f}, {0.6f, 0.45f, 0.45f}, 1),
      std::invalid_argument);
  CHECK_THROWS_AS(
      grid.add_refinement_region({0.4f, 0.25f, 0.25f}, {0.6f, 0.45f, 0.45f}, 3),
      std::invalid_argument);
  CHECK_THROWS_AS(grid.add_refinement_region({0.4f, 0.25f, 0.25f},
                                             {0.6f, 0.45f, 0.45f}, 2, -1),
                  std::invalid_argument);
  CHECK_THROWS_AS(
      grid.add_refinement_region({0.6f, 0.25f, 0.25f}, {0.4f, 0.45f, 0.45f}, 2),
      std::invalid_argument);
  CHECK_THROWS_AS(grid.level(99), std::out_of_range);
}

TEST_CASE("LbmNestedGrid 2:1 and 4:1 rest check stays calm over 30 steps",
          "[lbm]") {
  constexpr int nx = 16, ny = 16, nz = 16;
  constexpr float dx = 0.05f;
  constexpr double dt = 0.002;
  constexpr double nu = 0.01;
  constexpr int steps = 30;
  constexpr double rest_speed_tol = 1.0e-12;

  for (int factor : {2, 4}) {
    const lbm::LbmUnits units{static_cast<double>(dx), dt, 1.225, nu};
    lbm::LbmNestedGrid grid(sim::Lattice3D(nx, ny, nz, dx), units);
    grid.add_refinement_region({0.25f, 0.25f, 0.25f}, {0.55f, 0.55f, 0.55f},
                               factor, /*buffer_cells=*/2);

    // Enclose base domain in no-slip walls.
    auto &base = grid.level(0);
    for (int k = 0; k < nz; ++k) {
      for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
          if (i == 0 || i == nx - 1 || j == 0 || j == ny - 1 || k == 0 ||
              k == nz - 1) {
            base.set_solid(i, j, k);
          }
        }
      }
    }

    for (int step = 0; step < steps; ++step) {
      grid.step();
    }

    const auto diag = grid.diagnostics();
    CHECK(std::isfinite(diag.kinetic_energy_lb));
    CHECK(diag.max_speed_ms < rest_speed_tol);
    for (int l = 0; l < grid.level_count(); ++l) {
      CHECK(grid.level(l).diagnostics().max_speed_ms < rest_speed_tol);
    }
  }
}

TEST_CASE("LbmNestedGrid 3D Poiseuille channel flow through 2:1 fine patch",
          "[lbm]") {
  constexpr int nx = 12, ny = 12, nz = 10;
  constexpr double dx = 0.05;
  constexpr double dt = 0.005;
  constexpr double nu = 0.02;
  constexpr double gx = 0.05;  // m/s^2
  constexpr int steps = 1200;

  const lbm::LbmUnits units{dx, dt, 1.225, nu};
  lbm::LbmNestedGrid grid(sim::Lattice3D(nx, ny, nz, static_cast<float>(dx)),
                          units);

  // Place a 2:1 fine patch in the center of the channel (strictly in fluid).
  const float fdx = static_cast<float>(dx);
  grid.add_refinement_region({3.0f * fdx, 3.0f * fdx, 2.0f * fdx},
                             {9.0f * fdx, 9.0f * fdx, 8.0f * fdx}, 2);
  REQUIRE(grid.level_count() == 2);

  // No-slip walls at j = 0 and j = ny - 1 on the base grid (periodic in x, z).
  auto &base = grid.level(0);
  for (int k = 0; k < nz; ++k) {
    for (int i = 0; i < nx; ++i) {
      base.set_solid(i, 0, k);
      base.set_solid(i, ny - 1, k);
    }
  }

  const double speed_limit_ms =
      mach_stability_limit * lattice_sound_speed * units.velocity_scale_ms();
  for (int step = 0; step < steps; ++step) {
    grid.step({gx, 0.0, 0.0});
    if (step % 100 == 0) {
      const auto d = grid.diagnostics();
      REQUIRE(std::isfinite(d.kinetic_energy_lb));
      REQUIRE(d.max_speed_ms < speed_limit_ms);
    }
  }

  const auto final_diag = grid.diagnostics();
  REQUIRE(std::isfinite(final_diag.kinetic_energy_lb));
  CHECK(final_diag.max_speed_ms < speed_limit_ms);

  // Analytical centerline velocity: H = (ny - 2) * dx, u_max = gx H^2 / (8 nu).
  const double H = static_cast<double>(ny - 2) * dx;
  const double u_max_exact = gx * H * H / (8.0 * nu);
  const float x_mid = 0.5f * static_cast<float>(nx) * fdx;
  const float y_mid = 0.5f * static_cast<float>(ny) * fdx;
  const float z_mid = 0.5f * static_cast<float>(nz) * fdx;

  const auto u_center = grid.sample_world_velocity({x_mid, y_mid, z_mid});
  const double centerline_rel_err =
      std::abs(u_center[0] - u_max_exact) / u_max_exact;
  CHECK(centerline_rel_err < 0.03);
  CHECK(std::abs(u_center[1]) < 1.0e-3);
  CHECK(std::abs(u_center[2]) < 1.0e-3);

  // Check smooth velocity continuity across the coarse <-> fine x-interface
  // at x = 3 * dx along the channel centerline.
  const auto u_coarse_side =
      grid.sample_world_velocity({2.75f * fdx, y_mid, z_mid});
  const auto u_fine_side =
      grid.sample_world_velocity({3.25f * fdx, y_mid, z_mid});
  const double interface_jump_rel =
      std::abs(u_fine_side[0] - u_coarse_side[0]) / u_max_exact;
  CHECK(interface_jump_rel < 0.03);
}

TEST_CASE("LbmNestedGrid 4:1 nested bluff-body LES stays finite and bounded",
          "[lbm]") {
  constexpr int nx = 20, ny = 16, nz = 16;
  constexpr double dx = 0.05;
  constexpr double dt = 0.002;
  constexpr double nu = 5.0e-4;
  constexpr double smagorinsky_cs = 0.15;
  constexpr double gx = 1.5;        // m/s^2
  constexpr int coarse_steps = 40;  // = 160 finest-level substeps

  const lbm::LbmUnits units{dx, dt, 1.225, nu, smagorinsky_cs};
  lbm::LbmNestedGrid grid(sim::Lattice3D(nx, ny, nz, static_cast<float>(dx)),
                          units);

  // 4:1 refinement around a central bluff body (auto-creates 2:1 intermediate).
  grid.add_refinement_region({0.35f, 0.30f, 0.30f}, {0.65f, 0.50f, 0.50f}, 4,
                             /*buffer_cells=*/2);
  REQUIRE(grid.level_count() == 3);

  // Channel walls on level 0 (periodic in x).
  auto &base = grid.level(0);
  for (int k = 0; k < nz; ++k) {
    for (int j = 0; j < ny; ++j) {
      for (int i = 0; i < nx; ++i) {
        if (j == 0 || j == ny - 1 || k == 0 || k == nz - 1) {
          base.set_solid(i, j, k);
        }
      }
    }
  }

  // Central solid bluff-body obstacle across all 3 levels.
  grid.set_solid_box({0.425f, 0.35f, 0.35f}, {0.525f, 0.45f, 0.45f});

  const double speed_limit_ms =
      mach_stability_limit * lattice_sound_speed * units.velocity_scale_ms();
  double max_ke = 0.0;
  double first_half_max_ke = 0.0;

  for (int step = 0; step < coarse_steps; ++step) {
    grid.step({gx, 0.0, 0.0});
    const auto d = grid.diagnostics();
    REQUIRE(std::isfinite(d.kinetic_energy_lb));
    REQUIRE(std::isfinite(d.total_mass_lb));
    REQUIRE(d.max_speed_ms < speed_limit_ms);
    max_ke = std::max(max_ke, d.kinetic_energy_lb);
    if (step < coarse_steps / 2) {
      first_half_max_ke = std::max(first_half_max_ke, d.kinetic_energy_lb);
    }
  }

  // Forced flow accelerates smoothly without exponential blow-up.
  CHECK(grid.diagnostics().max_speed_ms > 0.05);
  CHECK(max_ke < 10.0 * first_half_max_ke + 1.0e-12);
}
