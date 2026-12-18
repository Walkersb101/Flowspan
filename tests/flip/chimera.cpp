#include "flip/chimera.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

#include "invariants.hpp"

namespace {

// Long, thin bottom rectangle (1.6 m x 0.4 m x 0.4 m) at 2 substeps/window,
// overlapped by a 45-degree tilted top channel (0.4 m x 0.8 m x 0.4 m) at 1
// substep/window pointing down into the top of the bottom tank.
flip::ChimeraSimulation make_angled_tank_chimera() {
  constexpr float h = 0.05f;
  flip::ChimeraDomainSpec bottom{
      sim::Lattice3D(32, 8, 8, h),
      sim::RigidTransform3D::identity(),
      2,
  };
  // Rotate -45 deg around z so local +y points up-right and local -y points
  // down-left into the top of the bottom tank around x = 0.8, y = 0.30.
  const float angle = -std::numbers::pi_v<float> / 4.0f;
  flip::ChimeraDomainSpec top{
      sim::Lattice3D(8, 24, 8, h),
      sim::RigidTransform3D::rotation_z(angle, {1.25f, 0.29f, 0.0f}),
      1,
  };
  return flip::ChimeraSimulation(bottom, top);
}

}  // namespace

TEST_CASE(
    "Static Chimera precomputes overlap fringes and samples rotated velocity",
    "[flip][chimera]") {
  auto chimera = make_angled_tank_chimera();
  REQUIRE_FALSE(chimera.fringe_faces(0).empty());
  REQUIRE_FALSE(chimera.fringe_faces(1).empty());

  // Set a uniform world velocity (1.2, -0.7, 0.3) in the rotated top domain's
  // local velocity buffers and verify world-space sampling recovers it.
  const std::array<float, 3> expected_world{1.2f, -0.7f, 0.3f};
  const auto local_v =
      chimera.spec(1).transform.vector_to_local(expected_world);
  auto &vel = chimera.domain(1).grid.velocity;
  std::fill(vel.u.values.begin(), vel.u.values.end(), local_v[0]);
  std::fill(vel.v.values.begin(), vel.v.values.end(), local_v[1]);
  std::fill(vel.w.values.begin(), vel.w.values.end(), local_v[2]);

  const auto sample_point = chimera.fringe_faces(0).front().world_position;
  const auto sampled = chimera.sample_world_velocity(1, sample_point);
  for (int axis = 0; axis < 3; ++axis)
    CHECK(sampled[axis] == Catch::Approx(expected_world[axis]).margin(1e-5f));

  // Verify world-space kinematic pressure sampling across the rotated overlap.
  auto &p_field = chimera.domain(1).grid.pressure;
  std::fill(p_field.values.begin(), p_field.values.end(), 3.25f);
  CHECK(chimera.sample_world_pressure(1, sample_point) ==
        Catch::Approx(3.25f).margin(1e-5f));
}

TEST_CASE("45-degree Chimera 2:1 multirate pours fluid into bottom rectangle",
          "[flip][chimera]") {
  auto chimera = make_angled_tank_chimera();

  // Seed a slug of fluid on the 45-degree ramp so it slides down into the
  // horizontal tank.
  chimera.seed_local_block(1, {0.06f, 0.40f, 0.05f}, {0.28f, 0.65f, 0.30f},
                           {8, 16, 8});

  const std::size_t initial_total = chimera.total_particles();
  const std::size_t initial_top = chimera.domain(1).particles.size();
  const double initial_energy =
      flip::test::specific_mechanical_energy(chimera.domain(0).particles,
                                             chimera.spec(0).transform) +
      flip::test::specific_mechanical_energy(chimera.domain(1).particles,
                                             chimera.spec(1).transform);
  REQUIRE(initial_total > 0);
  REQUIRE(initial_top > 0);

  std::size_t total_top_to_bottom = 0;
  constexpr float window_dt = 0.01f;
  for (int step = 0; step < 40; ++step) {
    const auto stats = chimera.step_window(window_dt);
    total_top_to_bottom += stats.markers_received[0];
    REQUIRE(chimera.total_particles() == initial_total);
    CHECK(std::isfinite(stats.max_fringe_pressure_jump));
    CHECK(std::isfinite(stats.max_abs_divergence[0]));
    CHECK(std::isfinite(stats.max_abs_divergence[1]));
    CHECK(stats.max_abs_divergence[0] < 5e-3f);
    CHECK(stats.max_abs_divergence[1] < 5e-3f);
    // Free-fall from ~1.1 m is ~4.6 m/s; guard against artificial energy
    // blow-up.
    CHECK(chimera.domain(0).diagnostics().max_speed < 6.0f);
    CHECK(chimera.domain(1).diagnostics().max_speed < 6.0f);
    const double energy =
        flip::test::specific_mechanical_energy(chimera.domain(0).particles,
                                               chimera.spec(0).transform) +
        flip::test::specific_mechanical_energy(chimera.domain(1).particles,
                                               chimera.spec(1).transform);
    CHECK(energy <= initial_energy * 1.15);
  }

  // Fluid from the tilted ramp must slide across the 45-degree overlap into the
  // bottom long-thin rectangle.
  CHECK(total_top_to_bottom > 0);
  CHECK(chimera.domain(0).particles.size() > initial_total - initial_top);
}

TEST_CASE("Static Chimera keeps a resting hydrostatic pool calm across overlap",
          "[flip][chimera]") {
  constexpr float h = 0.05f;
  flip::ChimeraDomainSpec left{
      sim::Lattice3D(12, 8, 8, h),
      sim::RigidTransform3D::identity(),
      2,
  };
  flip::ChimeraDomainSpec right{
      sim::Lattice3D(12, 8, 8, h),
      sim::RigidTransform3D::translation({0.60f, 0.0f, 0.0f}),
      1,
  };
  flip::ChimeraSimulation chimera(left, right);
  // Uniform resting pool spanning x in [0, 1.2], y in [0, 0.2], z in [0, 0.4].
  chimera.seed_local_block(0, {0.0f, 0.0f, 0.0f}, {0.60f, 0.20f, 0.40f},
                           {24, 8, 16});
  chimera.seed_local_block(1, {0.0f, 0.0f, 0.0f}, {0.60f, 0.20f, 0.40f},
                           {24, 8, 16});

  const std::size_t initial_total = chimera.total_particles();
  for (int step = 0; step < 10; ++step) {
    chimera.step_window(0.01f);
    REQUIRE(chimera.total_particles() == initial_total);
    CHECK(chimera.domain(0).diagnostics().max_speed < 0.25f);
    CHECK(chimera.domain(1).diagnostics().max_speed < 0.25f);
  }
}

TEST_CASE("Static Chimera couples 2:1 coarse-fine grids stably",
          "[flip][chimera]") {
  flip::ChimeraDomainSpec coarse{
      sim::Lattice3D(16, 8, 8, 0.05f),
      sim::RigidTransform3D::identity(),
      1,
  };
  // Fine 2:1 patch (h = 0.025) sitting above the right half of the coarse tank
  // and stepping at 2x rate.
  flip::ChimeraDomainSpec fine{
      sim::Lattice3D(12, 16, 16, 0.025f),
      sim::RigidTransform3D::translation({0.45f, 0.30f, 0.0f}),
      2,
  };
  flip::ChimeraSimulation chimera(coarse, fine);
  chimera.seed_local_block(1, {0.05f, 0.12f, 0.05f}, {0.20f, 0.22f, 0.30f},
                           {8, 8, 8});

  const std::size_t initial_total = chimera.total_particles();
  const double initial_energy =
      flip::test::specific_mechanical_energy(chimera.domain(0).particles,
                                             coarse.transform) +
      flip::test::specific_mechanical_energy(chimera.domain(1).particles,
                                             fine.transform);
  std::size_t transferred = 0;
  for (int step = 0; step < 25; ++step) {
    const auto stats = chimera.step_window(0.01f);
    transferred += stats.markers_received[0];
    REQUIRE(chimera.total_particles() == initial_total);
    CHECK(stats.max_abs_divergence[0] < 5e-3f);
    CHECK(stats.max_abs_divergence[1] < 1e-2f);
    CHECK(chimera.domain(0).diagnostics().max_speed < 6.0f);
    CHECK(chimera.domain(1).diagnostics().max_speed < 6.0f);
    const double energy = flip::test::specific_mechanical_energy(
                              chimera.domain(0).particles, coarse.transform) +
                          flip::test::specific_mechanical_energy(
                              chimera.domain(1).particles, fine.transform);
    CHECK(energy <= initial_energy * 1.15);
  }
  CHECK(transferred > 0);
}

TEST_CASE("Static Chimera supports 3 domains in a half-pipe configuration",
          "[flip][chimera]") {
  constexpr float h = 0.05f;
  const float angle = std::numbers::pi_v<float> / 4.0f;
  // Domain 0: horizontal tank (2x steps)
  // Domain 1: right -45 deg ramp (1x steps)
  // Domain 2: left +45 deg ramp (1x steps)
  flip::ChimeraSimulation chimera({
      {sim::Lattice3D(24, 10, 8, h), sim::RigidTransform3D::identity(), 2},
      {sim::Lattice3D(8, 20, 8, h),
       sim::RigidTransform3D::rotation_z(-angle, {0.90f, 0.29f, 0.0f}), 1},
      {sim::Lattice3D(8, 20, 8, h),
       sim::RigidTransform3D::rotation_z(angle, {0.0f, 0.0f, 0.0f}), 1},
  });
  REQUIRE(chimera.domain_count() == 3);
  REQUIRE_FALSE(chimera.fringe_faces(0).empty());
  REQUIRE_FALSE(chimera.fringe_faces(1).empty());
  REQUIRE_FALSE(chimera.fringe_faces(2).empty());

  // Seed water on the right ramp (domain 1).
  chimera.seed_local_block(1, {0.06f, 0.35f, 0.05f}, {0.28f, 0.50f, 0.30f},
                           {6, 12, 6});
  const std::size_t initial_total = chimera.total_particles();
  double initial_energy = 0.0;
  for (int d = 0; d < 3; ++d) {
    initial_energy += flip::test::specific_mechanical_energy(
        chimera.domain(d).particles, chimera.spec(d).transform);
  }
  REQUIRE(initial_total > 0);

  std::size_t received_by_bottom = 0;
  std::size_t received_by_left_ramp = 0;
  for (int step = 0; step < 100; ++step) {
    const auto stats = chimera.step_window(0.01f);
    received_by_bottom += stats.markers_received[0];
    received_by_left_ramp += stats.markers_received[2];
    REQUIRE(chimera.total_particles() == initial_total);
    double energy = 0.0;
    for (int d = 0; d < 3; ++d) {
      CHECK(stats.max_abs_divergence[d] < 5e-3f);
      CHECK(chimera.domain(d).diagnostics().max_speed < 6.0f);
      energy += flip::test::specific_mechanical_energy(
          chimera.domain(d).particles, chimera.spec(d).transform);
    }
    CHECK(energy <= initial_energy * 1.15);
  }
  // Fluid must traverse all N domains: right ramp (1) -> tank (0) -> left
  // ramp (2).
  CHECK(received_by_bottom > 0);
  CHECK(received_by_left_ramp > 0);
}

TEST_CASE("make_nested_chimera_specs builds 1x/2x/4x hierarchy and validates",
          "[flip][chimera]") {
  constexpr float base_h = 0.08f;
  const sim::Lattice3D base(16, 16, 16, base_h, {0.0f, 0.0f, 0.0f});
  const std::array<float, 3> world_min{0.40f, 0.40f, 0.40f};
  const std::array<float, 3> world_max{0.88f, 0.88f, 0.88f};

  const auto specs =
      flip::make_nested_chimera_specs(base, world_min, world_max, 4, 2);
  REQUIRE(specs.size() == 3);

  // Level 0 (1x): base lattice.
  CHECK(specs[0].lattice.spacing == Catch::Approx(base_h).margin(1e-7f));
  CHECK(specs[0].substeps_per_window == 1);
  CHECK(specs[0].lattice.nx == 16);
  CHECK(specs[0].lattice.ny == 16);
  CHECK(specs[0].lattice.nz == 16);

  // Level 1 (2x): h/2, 2 substeps, padded by 2 parent (base_h) cells around 4x.
  CHECK(specs[1].lattice.spacing == Catch::Approx(base_h * 0.5f).margin(1e-7f));
  CHECK(specs[1].substeps_per_window == 2);
  for (int axis = 0; axis < 3; ++axis) {
    CHECK(specs[1].lattice.origin[axis] == Catch::Approx(0.24f).margin(1e-6f));
  }
  CHECK(specs[1].lattice.nx == 20);
  CHECK(specs[1].lattice.ny == 20);
  CHECK(specs[1].lattice.nz == 20);

  // Level 2 (4x): h/4, 4 substeps, snapped to 2x parent cell boundaries.
  CHECK(specs[2].lattice.spacing ==
        Catch::Approx(base_h * 0.25f).margin(1e-7f));
  CHECK(specs[2].substeps_per_window == 4);
  for (int axis = 0; axis < 3; ++axis) {
    CHECK(specs[2].lattice.origin[axis] == Catch::Approx(0.40f).margin(1e-6f));
  }
  CHECK(specs[2].lattice.nx == 24);
  CHECK(specs[2].lattice.ny == 24);
  CHECK(specs[2].lattice.nz == 24);

  // Invalid refinement factors and buffer counts must throw.
  CHECK_THROWS_AS(
      flip::make_nested_chimera_specs(base, world_min, world_max, 1),
      std::invalid_argument);
  CHECK_THROWS_AS(
      flip::make_nested_chimera_specs(base, world_min, world_max, 3),
      std::invalid_argument);
  CHECK_THROWS_AS(
      flip::make_nested_chimera_specs(base, world_min, world_max, 4, -1),
      std::invalid_argument);
  CHECK_THROWS_AS(
      flip::make_nested_chimera_specs(base, world_max, world_min, 2),
      std::invalid_argument);
}

TEST_CASE("Chimera transfer uses the live domain FLIP ratio",
          "[flip][chimera]") {
  constexpr float h = 0.05f;
  const flip::ChimeraDomainSpec domain{sim::Lattice3D(8, 8, 8, h)};
  const flip::ChimeraOptions options{.world_gravity = {}};
  const auto particle_speed = [&](float ratio) {
    flip::ChimeraSimulation chimera({domain}, options);
    // Equal and opposite velocities at the same position deposit zero grid
    // velocity, so PIC returns zero and pure FLIP preserves the velocities.
    constexpr std::array<float, 3> position{4.5f * h, 4.5f * h, 4.5f * h};
    REQUIRE(chimera.add_world_particle(position, {1.0f, 0.0f, 0.0f}) == 0);
    REQUIRE(chimera.add_world_particle(position, {-1.0f, 0.0f, 0.0f}) == 0);
    chimera.domain(0).flip_ratio = ratio;
    chimera.step_window(0.004f);
    return chimera.domain(0).diagnostics().max_speed;
  };
  CHECK(particle_speed(0.0f) == Catch::Approx(0.0f).margin(1e-6f));
  CHECK(particle_speed(1.0f) == Catch::Approx(1.0f));
}

TEST_CASE("Nested 2:1 interior Chimera patch receives and returns particles",
          "[flip][chimera]") {
  constexpr float base_h = 0.05f;
  const sim::Lattice3D base(16, 16, 8, base_h);  // 0.8 x 0.8 x 0.4 m
  const auto specs = flip::make_nested_chimera_specs(
      base, {0.25f, 0.25f, 0.10f}, {0.55f, 0.55f, 0.30f}, 2, 0);
  REQUIRE(specs.size() == 2);

  flip::ChimeraSimulation chimera(specs);
  // Seed a falling block above the fine interior patch (y in [0.60, 0.72]).
  chimera.seed_local_block(0, {0.30f, 0.60f, 0.14f}, {0.20f, 0.12f, 0.12f},
                           {4, 3, 3}, {0.0f, -1.5f, 0.0f});
  const std::size_t initial_total = chimera.total_particles();
  REQUIRE(initial_total == 36);
  REQUIRE(chimera.domain(0).particles.size() == 36);
  REQUIRE(chimera.domain(1).particles.size() == 0);

  std::size_t peak_fine_particles = 0;
  for (int step = 0; step < 30; ++step) {
    chimera.step_window(0.008f);
    peak_fine_particles =
        std::max(peak_fine_particles, chimera.domain(1).particles.size());
    CHECK(chimera.total_particles() == initial_total);
    CHECK(chimera.domain(0).diagnostics().max_speed < 10.0f);
    CHECK(chimera.domain(1).diagnostics().max_speed < 10.0f);
  }
  CHECK(peak_fine_particles > 0);
}

TEST_CASE("ChimeraSimulation validates ChimeraOptions fields",
          "[flip][chimera]") {
  const flip::ChimeraDomainSpec domain{
      sim::Lattice3D(4, 4, 4, 0.05f),
      sim::RigidTransform3D::identity(),
      1,
  };
  {
    flip::ChimeraOptions opts;
    opts.pressure_tolerance = -1e-3f;
    CHECK_THROWS_AS(flip::ChimeraSimulation({domain}, opts),
                    std::invalid_argument);
  }
  {
    flip::ChimeraOptions opts;
    opts.velocity_tolerance = std::numeric_limits<float>::quiet_NaN();
    CHECK_THROWS_AS(flip::ChimeraSimulation({domain}, opts),
                    std::invalid_argument);
  }
  {
    flip::ChimeraOptions opts;
    opts.flip_ratio = 1.5f;
    CHECK_THROWS_AS(flip::ChimeraSimulation({domain}, opts),
                    std::invalid_argument);
  }
  {
    flip::ChimeraOptions opts;
    opts.world_gravity = {0.0f, std::numeric_limits<float>::infinity(), 0.0f};
    CHECK_THROWS_AS(flip::ChimeraSimulation({domain}, opts),
                    std::invalid_argument);
  }
}

TEST_CASE("2:1 nested Chimera APIC keeps a hydrostatic pool calm across fringe",
          "[flip][chimera][apic]") {
  constexpr float h_coarse = 0.05f;
  constexpr float h_fine = 0.025f;
  // Horizontal 2:1 interface at y = 0.20 m: coarse below (1x), fine above (2x).
  flip::ChimeraDomainSpec coarse{
      sim::Lattice3D(8, 4, 8, h_coarse, {0.0f, 0.0f, 0.0f}),
      sim::RigidTransform3D::identity(),
      1,
  };
  flip::ChimeraDomainSpec fine{
      sim::Lattice3D(16, 8, 16, h_fine, {0.0f, 0.20f, 0.0f}),
      sim::RigidTransform3D::identity(),
      2,
  };
  flip::ChimeraOptions options;
  options.transfer_mode = flip::TransferMode::apic;
  flip::ChimeraSimulation chimera(coarse, fine, options);

  // Verify exact 2:1 center-to-sample distance on the horizontal fringe.
  REQUIRE_FALSE(chimera.fringe_faces(0).empty());
  REQUIRE_FALSE(chimera.fringe_faces(1).empty());
  const float expected_2to1_distance = 0.5f * (h_coarse + h_fine);
  for (const auto &face : chimera.fringe_faces(0)) {
    CHECK(face.pressure_distance_m ==
          Catch::Approx(expected_2to1_distance).margin(1e-6f));
  }
  for (const auto &face : chimera.fringe_faces(1)) {
    CHECK(face.pressure_distance_m ==
          Catch::Approx(expected_2to1_distance).margin(1e-6f));
  }

  // Uniform resting pool spanning y in [0.0, 0.30] across the 2:1 interface.
  chimera.seed_local_block(0, {0.0f, 0.0f, 0.0f}, {0.40f, 0.20f, 0.40f},
                           {16, 8, 16});
  chimera.seed_local_block(1, {0.0f, 0.20f, 0.0f}, {0.40f, 0.10f, 0.40f},
                           {32, 8, 32});
  REQUIRE(chimera.domain(0).particles.size() > 0);
  REQUIRE(chimera.domain(1).particles.size() > 0);

  const std::size_t initial_total = chimera.total_particles();
  for (int step = 0; step < 15; ++step) {
    const auto stats = chimera.step_window(0.01f);
    REQUIRE(chimera.total_particles() == initial_total);
    CHECK(stats.max_abs_divergence[0] < 5e-3f);
    CHECK(stats.max_abs_divergence[1] < 5e-3f);
    CHECK(chimera.domain(0).diagnostics().max_speed < 0.25f);
    CHECK(chimera.domain(1).diagnostics().max_speed < 0.25f);
  }
}

TEST_CASE("2:1 nested Chimera APIC falling drop maintains energy and speed",
          "[flip][chimera][apic]") {
  flip::ChimeraDomainSpec coarse{
      sim::Lattice3D(16, 8, 8, 0.05f, {0.0f, 0.0f, 0.0f}),
      sim::RigidTransform3D::identity(),
      1,
  };
  flip::ChimeraDomainSpec fine{
      sim::Lattice3D(12, 16, 16, 0.025f, {0.45f, 0.30f, 0.0f}),
      sim::RigidTransform3D::identity(),
      2,
  };
  flip::ChimeraOptions options;
  options.transfer_mode = flip::TransferMode::apic;
  flip::ChimeraSimulation chimera(coarse, fine, options);

  chimera.seed_local_block(1, {0.50f, 0.42f, 0.05f}, {0.20f, 0.22f, 0.30f},
                           {8, 8, 8});
  const std::size_t initial_total = chimera.total_particles();
  REQUIRE(initial_total > 0);
  const double initial_energy =
      flip::test::specific_mechanical_energy(chimera.domain(0).particles,
                                             coarse.transform) +
      flip::test::specific_mechanical_energy(chimera.domain(1).particles,
                                             fine.transform);

  std::size_t transferred = 0;
  for (int step = 0; step < 20; ++step) {
    const auto stats = chimera.step_window(0.01f);
    transferred += stats.markers_received[0];
    REQUIRE(chimera.total_particles() == initial_total);
    CHECK(stats.max_abs_divergence[0] < 5e-3f);
    CHECK(stats.max_abs_divergence[1] < 1e-2f);
    CHECK(chimera.domain(0).diagnostics().max_speed < 6.0f);
    CHECK(chimera.domain(1).diagnostics().max_speed < 6.0f);
    const double energy = flip::test::specific_mechanical_energy(
                              chimera.domain(0).particles, coarse.transform) +
                          flip::test::specific_mechanical_energy(
                              chimera.domain(1).particles, fine.transform);
    CHECK(energy <= initial_energy * 1.15);
  }
  CHECK(transferred > 0);
}
