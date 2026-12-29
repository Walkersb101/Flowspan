#include "coupling/wind_water.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <stdexcept>

#include "sim/scene_config.hpp"

TEST_CASE("Wind waterfall runs the configured Chimera and nested air scene",
          "[coupling][sim]") {
  auto cfg = sim::SceneConfig::wind_waterfall();
  auto simulation = coupling::WindWaterfallSimulation::from_scene_config(cfg);
  REQUIRE(simulation.chimera().domain_count() == 2);
  REQUIRE(simulation.nested_air().level_count() == 2);
  CHECK(simulation.nested_air().level(1).lattice().spacing ==
        simulation.air().lattice().spacing / 2);
  CHECK(simulation.chimera().domain(0).transfer_mode ==
        flip::TransferMode::apic);
  CHECK(simulation.chimera().spec(1).transform.origin ==
        cfg.fluid_domains[1].transform.origin);
  CHECK(simulation.sink().origin == cfg.sinks.front().origin);
  CHECK(simulation.options().drag_coefficient == cfg.coupling.drag_coefficient);
  CHECK(simulation.time_coordinator().participant_count() == 2);

  for (int frame = 0; frame < 3; ++frame) {
    CHECK_THAT(simulation.step(),
               Catch::Matchers::WithinAbs(cfg.frame_dt_s, 1e-8));
  }
  CHECK(simulation.total_emitted() == 3 * 4 * 3 * 6);
  const auto diagnostics = simulation.diagnostics();
  CHECK(diagnostics.max_water_speed_ms < 2.0f);
  CHECK(diagnostics.max_air_mach < sim::sync::kLbmMachWarning);

  cfg.frame_dt_s = 0.0f;
  CHECK_THROWS_AS(coupling::WindWaterfallSimulation::from_scene_config(cfg),
                  std::invalid_argument);
}

TEST_CASE("Waterfall maps water obstacles onto the configured air lattice",
          "[coupling][sim]") {
  auto cfg = sim::SceneConfig::wind_waterfall();
  const float h = cfg.fluid_domains.front().lattice.spacing;
  cfg.air_domains.clear();
  cfg.air_domains.push_back(sim::AirDomainConfig{
      .lattice = sim::Lattice3D(26, 24, 16, h, {-h, 0.0f, 0.0f}),
  });
  auto simulation = coupling::WindWaterfallSimulation::from_scene_config(cfg);
  REQUIRE(simulation.air().lattice().nx == 26);
  REQUIRE(simulation.air().lattice().origin[0] == -h);
  auto &grid = simulation.chimera().domain(0).grid;
  grid.cell_types[grid.cells.index(5, 6, 7)] = flip::CellType::fluid;

  simulation.step();

  CHECK(simulation.air().cell_state(6, 6, 7) == lbm::CellState::solid);
  CHECK(simulation.air().cell_state(5, 6, 7) == lbm::CellState::fluid);
}

TEST_CASE("Coupled LBM air and FLIP water stay calm at hydrostatic rest",
          "[coupling][lbm][flip]") {
  constexpr float h = 0.05f;
  coupling::WindWaterOptions opts;
  opts.wind_accel_ms2 = {0.0, 0.0, 0.0};
  opts.lbm_substeps = 4;
  coupling::WindWaterSimulation sim(sim::Lattice3D(16, 10, 8, h), 0.008f, opts);
  sim.seed_water_block({0.0f, 0.0f, 0.0f}, {0.80f, 0.20f, 0.40f}, {32, 8, 16});

  const std::size_t initial_particles = sim.water().particles.size();
  for (int step = 0; step < 20; ++step) {
    sim.step();
    const auto d = sim.diagnostics();
    REQUIRE(d.water_particles == initial_particles);
    CHECK(d.max_water_speed_ms < 0.05f);
    CHECK(d.max_air_speed_ms < 0.05);
    CHECK(d.max_water_divergence < 5e-3f);
  }
}

TEST_CASE("Coupled LBM wind accelerates free-surface FLIP water stably",
          "[coupling][lbm][flip]") {
  constexpr float h = 0.05f;
  coupling::WindWaterOptions opts;
  opts.wind_accel_ms2 = {2.0, 0.0, 0.0};
  opts.lbm_substeps = 4;
  opts.drag_coefficient = 0.4f;
  coupling::WindWaterSimulation sim(sim::Lattice3D(16, 10, 8, h), 0.008f, opts);
  sim.seed_water_block({0.0f, 0.0f, 0.0f}, {0.80f, 0.20f, 0.40f}, {32, 8, 16});

  const std::size_t initial_particles = sim.water().particles.size();
  for (int step = 0; step < 30; ++step) {
    sim.step();
    const auto d = sim.diagnostics();
    REQUIRE(d.water_particles == initial_particles);
    CHECK(std::isfinite(d.max_water_speed_ms));
    CHECK(std::isfinite(d.max_air_speed_ms));
    CHECK(d.max_water_speed_ms < 4.0f);
    CHECK(d.max_air_speed_ms < 15.0);
    CHECK(d.max_water_divergence < 5e-3f);
  }

  const auto final_diag = sim.diagnostics();
  CHECK(final_diag.max_air_speed_ms > 0.2);
  CHECK(final_diag.mean_water_vx_ms > 1e-4);
}

TEST_CASE(
    "Waterfall source deflects under LBM crosswind and drains via outlet pipe",
    "[coupling][lbm][flip]") {
  constexpr float h = 0.05f;
  const sim::Lattice3D cube(16, 16, 10, h);  // 0.8 x 0.8 x 0.5 m
  const flip::ChimeraDomainSpec pipe{
      sim::Lattice3D(8, 6, 6, h),
      sim::RigidTransform3D::translation({0.75f, 0.0f, 0.10f}),
      1,
  };
  const sim::ParticleSource source{
      {0.15f, 0.65f, 0.15f},
      {0.10f, 0.08f, 0.20f},
      {3, 2, 4},
      {0.0f, -0.4f, 0.0f},
      6000,
  };
  const sim::ParticleSink sink{{0.25f, 0.0f, 0.0f}, {0.15f, 0.30f, 0.30f}};

  coupling::WindWaterOptions no_wind;
  no_wind.wind_accel_ms2 = {0.0, 0.0, 0.0};
  no_wind.drag_coefficient = 1.5f;

  coupling::WindWaterOptions strong_wind = no_wind;
  strong_wind.wind_accel_ms2 = {6.0, 0.0, 0.0};

  coupling::WindWaterfallSimulation calm(cube, pipe, source, sink, 0.008f,
                                         no_wind);
  coupling::WindWaterfallSimulation windy(cube, pipe, source, sink, 0.008f,
                                          strong_wind);

  for (int step = 0; step < 50; ++step) {
    calm.step();
    windy.step();
    CHECK(windy.diagnostics().max_water_speed_ms < 8.0f);
  }

  const auto mean_x = [](const flip::Particles &p) {
    double sum = 0.0;
    for (float x : p.x) sum += x;
    return p.size() ? sum / double(p.size()) : 0.0;
  };
  // Crosswind visibly bends the falling waterfall downwind (+x).
  CHECK(mean_x(windy.chimera().domain(0).particles) >
        mean_x(calm.chimera().domain(0).particles) + 0.01);
  CHECK(windy.total_emitted() > 0);
}

TEST_CASE("Waterfall emission follows simulated time across window sizes",
          "[coupling][lbm][flip]") {
  constexpr float h = 0.05f;
  constexpr float burst_period = 0.008f;
  const sim::Lattice3D cube(16, 16, 10, h);
  const flip::ChimeraDomainSpec pipe{
      sim::Lattice3D(8, 6, 6, h),
      sim::RigidTransform3D::translation({0.75f, 0.0f, 0.10f}),
      1,
  };
  constexpr int burst_size = 2;
  const sim::ParticleSource source{
      {0.15f, 0.65f, 0.15f},
      {0.10f, 0.08f, 0.20f},
      {burst_size, 1, 1},
  };
  coupling::WindWaterOptions options;
  options.lbm_substeps = 4;
  options.wind_accel_ms2 = {};
  constexpr int periods = 6;
  const auto emitted = [&](float target_dt, int windows) {
    coupling::WindWaterfallSimulation waterfall(cube, pipe, source, {},
                                                burst_period, options);
    double elapsed = 0.0;
    for (int window = 0; window < windows; ++window)
      elapsed += waterfall.step(target_dt);
    CHECK_THAT(elapsed,
               Catch::Matchers::WithinAbs(periods * burst_period, 1e-8));
    return static_cast<int>(waterfall.total_emitted());
  };

  const int full = emitted(0.008f, periods);
  const int half = emitted(0.004f, 2 * periods);
  // A 5.5 ms request snaps to three 2 ms LBM steps.
  const int snapped = emitted(0.0055f, 8);
  CHECK(std::abs(full - periods * burst_size) <= burst_size);
  CHECK(std::abs(full - half) <= burst_size);
  CHECK(std::abs(full - snapped) <= burst_size);
}

TEST_CASE(
    "Turbulent-air defaults keep wind-driven water stable with energy bound",
    "[coupling][lbm][flip]") {
  constexpr float h = 0.05f;
  constexpr double mach_limit = 0.3;
  coupling::WindWaterOptions opts;
  CHECK(opts.air_smagorinsky_cs == 0.15);
  CHECK(opts.air_kinematic_viscosity_m2_s == 0.0015);
  opts.wind_accel_ms2 = {2.0, 0.0, 0.0};
  coupling::WindWaterSimulation sim(sim::Lattice3D(16, 10, 8, h), 0.008f, opts);
  sim.seed_water_block({0.0f, 0.0f, 0.0f}, {0.80f, 0.20f, 0.40f}, {32, 8, 16});
  for (int step = 0; step < 60; ++step) {
    sim.step();
    const auto d = sim.diagnostics();
    REQUIRE(std::isfinite(d.max_air_speed_ms));
    CHECK(d.max_air_mach < mach_limit);
    CHECK(d.max_water_speed_ms < 4.0f);
    CHECK(d.max_water_divergence < 5e-3f);
  }
}

TEST_CASE("Hydrostatic rest holds with trilinear air drag and LES",
          "[coupling][lbm][flip]") {
  constexpr float h = 0.05f;
  coupling::WindWaterOptions opts;
  opts.wind_accel_ms2 = {0.0, 0.0, 0.0};
  coupling::WindWaterSimulation sim(sim::Lattice3D(16, 10, 8, h), 0.008f, opts);
  sim.seed_water_block({0.0f, 0.0f, 0.0f}, {0.80f, 0.20f, 0.40f}, {32, 8, 16});
  for (int step = 0; step < 40; ++step) {
    sim.step();
    const auto d = sim.diagnostics();
    CHECK(d.max_water_speed_ms < 0.05f);
    CHECK(d.max_air_speed_ms < 0.05);
  }
}

TEST_CASE("Nested 2:1 LBM air still deflects waterfall (skips solid water)",
          "[coupling][lbm][flip]") {
  constexpr float h = 0.05f;
  const sim::Lattice3D cube(16, 16, 10, h);
  const flip::ChimeraDomainSpec pipe{
      sim::Lattice3D(8, 6, 6, h),
      sim::RigidTransform3D::translation({0.75f, 0.0f, 0.10f}),
      1,
  };
  const sim::ParticleSource source{{0.15f, 0.65f, 0.15f},
                                   {0.10f, 0.08f, 0.20f},
                                   {3, 2, 4},
                                   {0, -0.4f, 0},
                                   4000};
  const sim::ParticleSink sink{{0.25f, 0.0f, 0.0f}, {0.15f, 0.30f, 0.30f}};

  coupling::WindWaterOptions calm_opts;
  calm_opts.wind_accel_ms2 = {0.0, 0.0, 0.0};
  calm_opts.drag_coefficient = 1.8f;
  coupling::WindWaterfallSimulation calm(cube, pipe, source, sink, 0.008f,
                                         calm_opts);
  calm.add_air_refinement_region({0.10f, 0.10f, 0.10f}, {0.65f, 0.70f, 0.40f},
                                 2, 1);

  coupling::WindWaterOptions windy_opts = calm_opts;
  windy_opts.wind_accel_ms2 = {6.0, 0.0, 0.0};
  coupling::WindWaterfallSimulation windy(cube, pipe, source, sink, 0.008f,
                                          windy_opts);
  windy.add_air_refinement_region({0.10f, 0.10f, 0.10f}, {0.65f, 0.70f, 0.40f},
                                  2, 1);

  for (int step = 0; step < 50; ++step) {
    calm.step();
    windy.step();
  }

  const auto mean_x = [](const flip::Particles &p) {
    double sum = 0.0;
    for (float x : p.x) sum += x;
    return p.size() ? sum / double(p.size()) : 0.0;
  };
  CHECK(mean_x(windy.chimera().domain(0).particles) >
        mean_x(calm.chimera().domain(0).particles) + 0.01);
}

TEST_CASE("Waterfall only refills solids owned by water on each air level",
          "[coupling][lbm][flip]") {
  constexpr float h = 0.0625f;
  const sim::Lattice3D lattice(12, 12, 12, h);
  coupling::WindWaterOptions options;
  options.wind_accel_ms2 = {};
  coupling::WindWaterfallSimulation waterfall(
      std::vector<flip::ChimeraDomainSpec>{{lattice, {}, 1}},
      sim::ParticleSource{.max_particles = 0}, {}, 0.008f, options);
  const int fine_level = waterfall.add_air_refinement_region(
      {2 * h, 2 * h, 2 * h}, {10 * h, 10 * h, 10 * h}, 2, 0);
  auto &base = waterfall.nested_air().level(0);
  auto &fine = waterfall.nested_air().level(fine_level);
  base.set_solid(5, 5, 5);
  fine.set_solid(6, 6, 6);

  // Both static cells lie in wet water cell (5, 5, 5). A separate wet
  // cell creates water-owned obstacles at both resolutions.
  auto &types = waterfall.chimera().domain(0).grid.cell_types;
  types[lattice.index(5, 5, 5)] = flip::CellType::fluid;
  types[lattice.index(6, 6, 6)] = flip::CellType::fluid;
  waterfall.step();
  CHECK(base.cell_state(6, 6, 6) == lbm::CellState::solid);
  CHECK(fine.cell_state(8, 8, 8) == lbm::CellState::solid);

  types[lattice.index(5, 5, 5)] = flip::CellType::air;
  types[lattice.index(6, 6, 6)] = flip::CellType::air;
  waterfall.step();
  CHECK(base.cell_state(5, 5, 5) == lbm::CellState::solid);
  CHECK(fine.cell_state(6, 6, 6) == lbm::CellState::solid);
  CHECK(base.cell_state(6, 6, 6) == lbm::CellState::fluid);
  CHECK(fine.cell_state(8, 8, 8) == lbm::CellState::fluid);
}

TEST_CASE("Waterfall stability reports a nonconverged Chimera window",
          "[coupling][lbm][flip]") {
  const sim::Lattice3D lattice(8, 8, 8, 0.0625f);
  const std::vector<flip::ChimeraDomainSpec> domains{{lattice, {}, 1}};
  coupling::WindWaterOptions options;
  options.wind_accel_ms2 = {};
  options.air_kinematic_viscosity_m2_s = 0.1;
  coupling::WindWaterfallSimulation waterfall(
      domains, sim::ParticleSource{.max_particles = 0}, {}, 0.008f, options);

  // Chimera needs at least two iterations to confirm convergence.
  waterfall.chimera() = flip::ChimeraSimulation(
      domains, flip::ChimeraOptions{.max_iterations = 1});
  waterfall.step();
  const auto warning = waterfall.stability();
  CHECK(warning.level == sim::sync::StabilityLevel::warning);
  CHECK(warning.message.find("Chimera coupling did not converge") !=
        std::string::npos);

  waterfall.chimera() = flip::ChimeraSimulation(domains);
  waterfall.step();
  CHECK(waterfall.stability().level == sim::sync::StabilityLevel::ok);
}

TEST_CASE("Waterfall spray stays bounded and drifts with nested LBM wind",
          "[coupling][spray]") {
  constexpr float h = 0.05f;
  constexpr float dt = 0.008f;
  const sim::Lattice3D cube(16, 16, 10, h);
  const flip::ChimeraDomainSpec pipe{
      sim::Lattice3D(8, 6, 6, h),
      sim::RigidTransform3D::translation({0.75f, 0.0f, 0.10f}),
      1,
  };
  const sim::ParticleSource source{{0.15f, 0.65f, 0.15f},
                                   {0.10f, 0.08f, 0.20f},
                                   {3, 2, 4},
                                   {0.0f, -0.4f, 0.0f},
                                   2000};
  coupling::WindWaterOptions options;
  options.wind_accel_ms2 = {};
  // Keep FLIP identical in both runs so only drag on the spray can cause drift.
  options.drag_coefficient = 0.0f;
  options.funnel_left_height_m = 0.12f;
  options.spray.max_particles = 32;
  coupling::WindWaterfallSimulation calm(cube, pipe, source, {}, dt, options);
  options.wind_accel_ms2 = {6.0, 0.0, 0.0};
  coupling::WindWaterfallSimulation windy(cube, pipe, source, {}, dt, options);

  const auto mean_x = [](const spray::SprayParticles &spray) {
    double sum = 0.0;
    for (float x : spray.x) sum += x;
    return sum / double(spray.size());
  };
  constexpr float no_spawn_speed_ms = 100.0f;
  constexpr int spawn_step = 20;
  constexpr int drift_check_step = 28;
  for (auto *waterfall : {&calm, &windy}) {
    waterfall->add_air_refinement_region({0.10f, 0.10f, 0.10f},
                                         {0.65f, 0.70f, 0.40f}, 2, 1);
    waterfall->options().spray.spawn_speed_threshold_ms = no_spawn_speed_ms;
  }

  std::size_t cohort_size = 0;
  for (int step = 0; step < 50; ++step) {
    for (auto *waterfall : {&calm, &windy}) {
      auto &spray_options = waterfall->options().spray;
      spray_options.spawn_speed_threshold_ms =
          step == spawn_step || step > drift_check_step
              ? options.spray.spawn_speed_threshold_ms
              : no_spawn_speed_ms;
      waterfall->step();
      const auto &spray = waterfall->spray();
      REQUIRE(spray.size() <= options.spray.max_particles);
      for (std::size_t i = 0; i < spray.size(); ++i) {
        const float floor =
            options.funnel_left_height_m * (1.0f - spray.x[i] / (cube.nx * h));
        CHECK(spray.y[i] > floor);
        CHECK(spray.age[i] < spray.lifetime[i]);
        CHECK(std::hypot(spray.vx[i], spray.vy[i], spray.vz[i]) < 8.0f);
      }
    }
    if (step == spawn_step) {
      cohort_size = calm.spray().size();
      REQUIRE(cohort_size > 0);
      REQUIRE(windy.spray().x == calm.spray().x);
    }
    if (step == drift_check_step) {
      // Follow the same droplets through both runs before resuming emission.
      REQUIRE(calm.spray().size() == cohort_size);
      REQUIRE(windy.spray().size() == cohort_size);
      CHECK(mean_x(windy.spray()) > mean_x(calm.spray()) + 0.001);
    }
  }
}

TEST_CASE("A hydrostatic waterfall pool releases no spray",
          "[coupling][spray]") {
  constexpr float h = 0.05f;
  const sim::Lattice3D cube(12, 10, 8, h);
  const flip::ChimeraDomainSpec pipe{
      sim::Lattice3D(8, 6, 6, h),
      sim::RigidTransform3D::translation({0.8f, 0.0f, 0.0f}), 1};
  const sim::ParticleSource disabled_source{.max_particles = 0};
  coupling::WindWaterOptions options;
  options.wind_accel_ms2 = {};
  coupling::WindWaterfallSimulation waterfall(cube, pipe, disabled_source, {},
                                              0.008f, options);
  options.spray.max_particles = 0;
  coupling::WindWaterfallSimulation reference(cube, pipe, disabled_source, {},
                                              0.008f, options);

  for (auto *simulation : {&waterfall, &reference}) {
    auto &pool = simulation->chimera().domain(0);
    sim::emit_particles(pool.particles,
                        {{0.0f, 0.0f, 0.0f}, {0.6f, 0.15f, 0.4f}, {24, 6, 16}});
    pool.transfer_particles_to_grid();
    REQUIRE_FALSE(pool.particles.x.empty());
  }

  for (int step = 0; step < 20; ++step) {
    waterfall.step();
    reference.step();
    CHECK(waterfall.spray().empty());
    const auto rest = waterfall.diagnostics();
    const auto baseline = reference.diagnostics();
    CHECK(rest.max_water_speed_ms < 0.05f);
    // Moving-mask transients are present even with spray disabled.
    CHECK(rest.max_air_speed_ms == baseline.max_air_speed_ms);
    CHECK(rest.max_water_speed_ms == baseline.max_water_speed_ms);
  }
}
