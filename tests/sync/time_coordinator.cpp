#include "sync/time_coordinator.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <stdexcept>

TEST_CASE("TimeCoordinator aligns adaptive FLIP to fixed-dt LBM rendezvous",
          "[sync]") {
  using namespace sim::sync;

  TimeCoordinator coord;
  const int lbm = coord.add_participant(ParticipantSpec{
      .name = "lbm_air",
      .fixed_step = true,
      .fixed_dt_s = 0.002,
      .max_substeps = 32,
  });
  const int flip = coord.add_participant(ParticipantSpec{
      .name = "flip_water",
      .fixed_step = false,
      .max_substeps = 16,
  });
  coord.add_coupling(lbm, flip, CouplingPolicy::rendezvous_at_window);

  // Requested 0.0063 s window snaps to 3 LBM steps = 0.006 s.
  // FLIP wants dt <= 0.0025 s, so it takes 3 substeps of 0.002 s to land
  // cleanly on t = 1.006 s.
  const auto plan =
      coord.plan_window(1.0, 0.0063, {StepProposal{0.0}, StepProposal{0.0025}});
  CHECK(plan.window.start_seconds == Catch::Approx(1.0));
  CHECK(plan.window.end_seconds == Catch::Approx(1.006));
  CHECK(plan.participants[lbm].substeps == 3);
  CHECK(plan.participants[lbm].step_dt_s == Catch::Approx(0.002));
  CHECK(plan.participants[flip].substeps == 3);
  CHECK(plan.participants[flip].step_dt_s == Catch::Approx(0.002));
  CHECK(plan.participants[flip].intervals.back().end_seconds ==
        Catch::Approx(plan.participants[lbm].intervals.back().end_seconds));
  CHECK_FALSE(plan.any_substep_cap_hit);
}

TEST_CASE("TimeCoordinator enforces lockstep components and substep caps",
          "[sync]") {
  using namespace sim::sync;

  TimeCoordinator coord;
  const int d0 = coord.add_participant(ParticipantSpec{
      .name = "flip_domain_0",
      .max_substeps = 8,
  });
  const int d1 = coord.add_participant(ParticipantSpec{
      .name = "flip_domain_1",
      .max_substeps = 8,
  });
  const int sph = coord.add_participant(ParticipantSpec{
      .name = "sph_foam",
      .max_substeps = 16,
  });
  coord.add_coupling(d0, d1, CouplingPolicy::lockstep);
  coord.add_coupling(d1, sph, CouplingPolicy::rendezvous_at_window);

  // d0 wants 0.01 s, d1 wants 0.002 s -> lockstep pair shares 0.002 s (5 steps
  // over 0.01 s). sph wants 0.0005 s -> needs 20 steps, capped at 16.
  const auto plan = coord.plan_window(
      0.0, 0.01,
      {StepProposal{0.01}, StepProposal{0.002}, StepProposal{0.0005}});
  CHECK(plan.participants[d0].substeps == 5);
  CHECK(plan.participants[d1].substeps == 5);
  CHECK(plan.participants[d0].step_dt_s == Catch::Approx(0.002));
  CHECK(plan.participants[d1].step_dt_s == Catch::Approx(0.002));
  CHECK(plan.participants[sph].substeps == 16);
  CHECK(plan.participants[sph].hit_substep_cap);
  CHECK(plan.any_substep_cap_hit);
}

TEST_CASE("TimeCoordinator rejects invalid specs, edges, and proposals",
          "[sync]") {
  using namespace sim::sync;

  TimeCoordinator coord;
  CHECK_THROWS_AS(coord.add_participant(ParticipantSpec{.name = ""}),
                  std::invalid_argument);
  CHECK_THROWS_AS(
      coord.add_participant(ParticipantSpec{.name = "a", .max_substeps = 0}),
      std::invalid_argument);
  CHECK_THROWS_AS(coord.add_participant(ParticipantSpec{
                      .name = "lbm", .fixed_step = true, .fixed_dt_s = 0.0}),
                  std::invalid_argument);

  const int a = coord.add_participant(ParticipantSpec{.name = "a"});
  CHECK_THROWS_AS(coord.add_coupling(a, a), std::invalid_argument);
  CHECK_THROWS_AS(coord.add_coupling(a, 5), std::out_of_range);
  CHECK_THROWS_AS(coord.plan_window(0.0, 0.01, {}), std::invalid_argument);
  CHECK_THROWS_AS(coord.plan_window(0.0, -0.01, {StepProposal{0.01}}),
                  std::invalid_argument);
  CHECK_THROWS_AS(coord.plan_window(0.0, 0.01, {StepProposal{0.0}}),
                  std::invalid_argument);
}

TEST_CASE("evaluate_stability classifies ok, warning, and critical regimes",
          "[sync]") {
  using namespace sim::sync;

  const auto ok = evaluate_stability(0.4, 0.08, 0.65, 2, 16, 3, false);
  CHECK(ok.level == StabilityLevel::ok);
  CHECK(ok.message.find("2x") != std::string::npos);

  const auto warn = evaluate_stability(0.5, 0.18, 0.65, 1, 16, 3, false);
  CHECK(warn.level == StabilityLevel::warning);

  const auto cap = evaluate_stability(0.7, 0.05, 0.65, 16, 16, 3, true);
  CHECK(cap.level == StabilityLevel::warning);
  CHECK(cap.substep_cap_hit);

  const auto crit = evaluate_stability(0.5, 0.28, 0.65, 1, 16, 3, false);
  CHECK(crit.level == StabilityLevel::critical);
}

TEST_CASE("TimeCoordinator flags incompatible fixed timesteps after updates",
          "[sync]") {
  using namespace sim::sync;

  TimeCoordinator coord;
  const int fine = coord.add_participant(
      ParticipantSpec{.name = "fine", .fixed_step = true, .fixed_dt_s = 0.001});
  const int coarse = coord.add_participant(ParticipantSpec{
      .name = "coarse", .fixed_step = true, .fixed_dt_s = 0.002});
  const auto plan_window = [&] {
    return coord.plan_window(0.0, 0.006, {StepProposal{}, StepProposal{}});
  };

  const auto aligned = plan_window();
  CHECK_FALSE(aligned.any_substep_cap_hit);
  CHECK(aligned.participants[fine].substeps == 6);
  CHECK(aligned.participants[coarse].substeps == 3);

  coord.set_fixed_dt(coarse, 0.004);
  const auto misaligned = plan_window();
  CHECK(misaligned.any_substep_cap_hit);
  CHECK_FALSE(misaligned.participants[fine].hit_substep_cap);
  CHECK(misaligned.participants[coarse].hit_substep_cap);

  coord.set_fixed_dt(coarse, 0.003);
  const auto realigned = plan_window();
  CHECK_FALSE(realigned.any_substep_cap_hit);
  CHECK(realigned.participants[coarse].substeps == 2);
}
