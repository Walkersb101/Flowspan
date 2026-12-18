#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "sync/window_schedule.hpp"

namespace sim::sync {

// Physical stability thresholds for live diagnostics and UI warnings.
inline constexpr double kFlipCflWarning = 0.9;
inline constexpr double kFlipCflCritical = 1.5;
inline constexpr double kLbmMachWarning = 0.15;
inline constexpr double kLbmMachCritical = 0.25;
inline constexpr double kLbmTauWarning = 0.52;
inline constexpr double kLbmTauCritical = 0.505;

enum class StabilityLevel { ok, warning, critical };

struct StabilityStatus {
  StabilityLevel level = StabilityLevel::ok;
  double flip_cfl = 0.0;
  double lbm_mach = 0.0;
  double lbm_tau_plus = 0.0;
  int flip_substeps = 1;
  int flip_max_substeps = 1;
  int lbm_substeps = 1;
  bool substep_cap_hit = false;
  std::string message = "Stable";
};

// Evaluate a StabilityStatus from live solver metrics.
StabilityStatus evaluate_stability(double flip_cfl, double lbm_mach,
                                   double lbm_tau_plus, int flip_substeps,
                                   int flip_max_substeps, int lbm_substeps,
                                   bool substep_cap_hit);

// How two coupled participants align their timesteps inside a window.
enum class CouplingPolicy {
  // Participants take identical substeps (e.g., Chimera or MPI split peers).
  lockstep,
  // Participants may substep at different rates but must land on the exact
  // same window end time (e.g., adaptive FLIP coupled to fixed-dt LBM).
  rendezvous_at_window,
};

struct ParticipantSpec {
  std::string name;
  // When true, this participant advances in fixed increments of fixed_dt_s
  // (e.g., an LBM solver with fixed acoustic scaling).
  bool fixed_step = false;
  double fixed_dt_s = 0.0;
  double min_dt_s = 1.0e-6;
  double max_dt_s = 1.0;
  int max_substeps = 16;
};

struct StepProposal {
  // Desired maximum stable timestep (s), e.g. from CFL condition.
  double desired_dt_s = 0.0;
};

struct ParticipantPlan {
  int participant_id = -1;
  int substeps = 1;
  double step_dt_s = 0.0;
  // Also set when the schedule cannot honor the participant's fixed dt.
  bool hit_substep_cap = false;
  std::vector<TimeInterval> intervals;
};

struct WindowPlan {
  TimeInterval window{0.0, 0.0};
  std::vector<ParticipantPlan> participants;
  bool any_substep_cap_hit = false;
};

// Graph-based global time synchronizer. Solvers register as nodes, declare
// coupling edges (lockstep or window-rendezvous), and submit desired timesteps.
// plan_window() negotiates a synchronized schedule so every participant lands
// cleanly on coupling boundaries without floating-point drift.
class TimeCoordinator {
 public:
  int add_participant(ParticipantSpec spec);
  void add_coupling(
      int node_a, int node_b,
      CouplingPolicy policy = CouplingPolicy::rendezvous_at_window);

  std::size_t participant_count() const { return specs_.size(); }
  const ParticipantSpec &participant(int id) const;
  void set_fixed_dt(int id, double new_fixed_dt_s);

  // Negotiate a synchronized schedule starting at t_start_s for a requested
  // window duration target_window_dt_s.
  // - If any participant has fixed_step == true, the duration is snapped to
  //   a multiple of the finest fixed dt. Incompatible fixed participants are
  //   flagged in the returned plan.
  // - Participants connected by lockstep edges share the minimum desired dt
  //   across their connected component.
  WindowPlan plan_window(double t_start_s, double target_window_dt_s,
                         const std::vector<StepProposal> &proposals) const;

 private:
  struct Edge {
    int a = -1;
    int b = -1;
    CouplingPolicy policy = CouplingPolicy::rendezvous_at_window;
  };

  std::vector<ParticipantSpec> specs_;
  std::vector<Edge> edges_;
};

}  // namespace sim::sync
