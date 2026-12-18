#include "sync/time_coordinator.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace sim::sync {

namespace {

void require_positive_finite(double value, const char *label) {
  if (!std::isfinite(value) || !(value > 0.0))
    throw std::invalid_argument(std::string(label) +
                                " must be finite and positive");
}

}  // namespace

StabilityStatus evaluate_stability(double flip_cfl, double lbm_mach,
                                   double lbm_tau_plus, int flip_substeps,
                                   int flip_max_substeps, int lbm_substeps,
                                   bool substep_cap_hit) {
  StabilityStatus status;
  status.flip_cfl = flip_cfl;
  status.lbm_mach = lbm_mach;
  status.lbm_tau_plus = lbm_tau_plus;
  status.flip_substeps = flip_substeps;
  status.flip_max_substeps = flip_max_substeps;
  status.lbm_substeps = lbm_substeps;
  status.substep_cap_hit = substep_cap_hit;

  auto elevate = [&](StabilityLevel next, const std::string &reason) {
    if (static_cast<int>(next) > static_cast<int>(status.level)) {
      status.level = next;
      status.message = reason;
    } else if (next == status.level && status.level != StabilityLevel::ok &&
               status.message != reason) {
      status.message += "; " + reason;
    }
  };

  if (!std::isfinite(flip_cfl) || !std::isfinite(lbm_mach)) {
    elevate(StabilityLevel::critical, "Non-finite velocity or Mach number");
    return status;
  }

  if (lbm_mach >= kLbmMachCritical) {
    elevate(StabilityLevel::critical,
            "LBM Mach critical - reduce wind or LBM dt");
  } else if (lbm_mach >= kLbmMachWarning) {
    elevate(StabilityLevel::warning, "LBM Mach elevated");
  }

  if (lbm_tau_plus > 0.0) {
    if (lbm_tau_plus <= kLbmTauCritical) {
      elevate(StabilityLevel::critical,
              "LBM tau+ near 0.5 - increase viscosity or grid resolution");
    } else if (lbm_tau_plus <= kLbmTauWarning) {
      elevate(StabilityLevel::warning, "LBM tau+ low");
    }
  }

  if (flip_cfl >= kFlipCflCritical) {
    elevate(StabilityLevel::critical,
            "FLIP CFL critical - increase max substeps or reduce dt");
  } else if (substep_cap_hit) {
    elevate(StabilityLevel::warning,
            "Substep cap reached - increase max substeps or reduce dt");
  } else if (flip_cfl >= kFlipCflWarning) {
    elevate(StabilityLevel::warning, "FLIP CFL elevated");
  }

  if (status.level == StabilityLevel::ok) {
    if (flip_substeps > 1) {
      status.message =
          "Stable (auto-substepping " + std::to_string(flip_substeps) + "x)";
    } else {
      status.message = "Stable";
    }
  }
  return status;
}

int TimeCoordinator::add_participant(ParticipantSpec spec) {
  if (spec.name.empty())
    throw std::invalid_argument("Participant name must not be empty");
  if (spec.max_substeps < 1)
    throw std::invalid_argument("Participant max_substeps must be >= 1");
  require_positive_finite(spec.min_dt_s, "Participant min_dt_s");
  require_positive_finite(spec.max_dt_s, "Participant max_dt_s");
  if (spec.min_dt_s > spec.max_dt_s)
    throw std::invalid_argument("Participant min_dt_s exceeds max_dt_s");
  if (spec.fixed_step) {
    require_positive_finite(spec.fixed_dt_s, "Participant fixed_dt_s");
  }
  const int id = static_cast<int>(specs_.size());
  specs_.push_back(std::move(spec));
  return id;
}

void TimeCoordinator::add_coupling(int node_a, int node_b,
                                   CouplingPolicy policy) {
  const int count = static_cast<int>(specs_.size());
  if (node_a < 0 || node_a >= count || node_b < 0 || node_b >= count)
    throw std::out_of_range("Coupling node index out of range");
  if (node_a == node_b)
    throw std::invalid_argument("Self-coupling edge is not allowed");
  edges_.push_back(Edge{node_a, node_b, policy});
}

const ParticipantSpec &TimeCoordinator::participant(int id) const {
  if (id < 0 || id >= static_cast<int>(specs_.size()))
    throw std::out_of_range("Participant index out of range");
  return specs_[static_cast<std::size_t>(id)];
}

void TimeCoordinator::set_fixed_dt(int id, double new_fixed_dt_s) {
  if (id < 0 || id >= static_cast<int>(specs_.size()))
    throw std::out_of_range("Participant index out of range");
  require_positive_finite(new_fixed_dt_s, "Participant fixed_dt_s");
  auto &spec = specs_[static_cast<std::size_t>(id)];
  if (!spec.fixed_step)
    throw std::invalid_argument("Participant is not a fixed-step solver");
  spec.fixed_dt_s = new_fixed_dt_s;
}

WindowPlan TimeCoordinator::plan_window(
    double t_start_s, double target_window_dt_s,
    const std::vector<StepProposal> &proposals) const {
  if (!std::isfinite(t_start_s))
    throw std::invalid_argument("t_start_s must be finite");
  require_positive_finite(target_window_dt_s, "target_window_dt_s");
  if (specs_.empty())
    throw std::invalid_argument("TimeCoordinator has no participants");
  if (proposals.size() != specs_.size())
    throw std::invalid_argument("Proposal count must match participant count");

  const std::size_t n = specs_.size();
  for (std::size_t i = 0; i < n; ++i) {
    if (!specs_[i].fixed_step) {
      require_positive_finite(proposals[i].desired_dt_s,
                              "Proposal desired_dt_s");
    }
  }

  // 1. Determine the synchronized window duration. If any participant has a
  //    fixed timestep (e.g., LBM acoustic dt), snap the window duration to an
  //    integer multiple of the finest fixed_dt_s so adaptive solvers align
  //    cleanly to the fixed-step rendezvous boundary.
  double window_dt = target_window_dt_s;
  double finest_fixed_dt = std::numeric_limits<double>::infinity();
  int finest_fixed_cap = 1;
  bool fixed_window_cap_hit = false;
  for (const auto &spec : specs_) {
    if (spec.fixed_step && spec.fixed_dt_s < finest_fixed_dt) {
      finest_fixed_dt = spec.fixed_dt_s;
      finest_fixed_cap = spec.max_substeps;
    }
  }
  if (std::isfinite(finest_fixed_dt)) {
    const double raw_fixed_steps =
        std::max(1.0, std::round(target_window_dt_s / finest_fixed_dt));
    fixed_window_cap_hit =
        raw_fixed_steps > static_cast<double>(finest_fixed_cap);
    const int fixed_steps = static_cast<int>(
        std::min(raw_fixed_steps, static_cast<double>(finest_fixed_cap)));
    window_dt = static_cast<double>(fixed_steps) * finest_fixed_dt;
  }

  const double t_end_s = t_start_s + window_dt;
  if (!(t_start_s < t_end_s))
    throw std::length_error("Synchronized window cannot advance the clock");

  // 2. Group nodes connected by lockstep edges using union-find so every
  //    lockstep component shares the tightest (minimum) proposed dt.
  std::vector<int> parent(n);
  std::iota(parent.begin(), parent.end(), 0);
  auto find_root = [&](int x) {
    while (parent[static_cast<std::size_t>(x)] != x) {
      parent[static_cast<std::size_t>(x)] =
          parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(x)])];
      x = parent[static_cast<std::size_t>(x)];
    }
    return x;
  };
  for (const auto &edge : edges_) {
    if (edge.policy == CouplingPolicy::lockstep) {
      const int ra = find_root(edge.a);
      const int rb = find_root(edge.b);
      if (ra != rb) parent[static_cast<std::size_t>(rb)] = ra;
    }
  }

  std::vector<double> comp_dt(n, std::numeric_limits<double>::infinity());
  std::vector<int> comp_max_substeps(n, std::numeric_limits<int>::max());
  std::vector<bool> comp_has_fixed(n, false);
  for (std::size_t i = 0; i < n; ++i) {
    const int r = find_root(static_cast<int>(i));
    const auto &spec = specs_[i];
    if (spec.fixed_step) comp_has_fixed[static_cast<std::size_t>(r)] = true;
    const double node_dt = spec.fixed_step
                               ? spec.fixed_dt_s
                               : std::clamp(proposals[i].desired_dt_s,
                                            spec.min_dt_s, spec.max_dt_s);
    comp_dt[static_cast<std::size_t>(r)] =
        std::min(comp_dt[static_cast<std::size_t>(r)], node_dt);
    comp_max_substeps[static_cast<std::size_t>(r)] = std::min(
        comp_max_substeps[static_cast<std::size_t>(r)], spec.max_substeps);
  }

  // 3. Build each participant's exact substep schedule over [t_start, t_end].
  constexpr double kStepCountEpsilon = 1.0e-9;
  constexpr double kFixedStepCountTolerance = 1.0e-6;
  WindowPlan plan;
  plan.window = TimeInterval{t_start_s, t_end_s};
  plan.participants.resize(n);
  plan.any_substep_cap_hit = fixed_window_cap_hit;

  for (std::size_t i = 0; i < n; ++i) {
    const int r = find_root(static_cast<int>(i));
    const double dt_limit = comp_dt[static_cast<std::size_t>(r)];
    const int max_sub = comp_max_substeps[static_cast<std::size_t>(r)];

    double required_steps_d = 1.0;
    if (comp_has_fixed[static_cast<std::size_t>(r)]) {
      required_steps_d = std::max(1.0, std::round(window_dt / dt_limit));
    } else {
      required_steps_d =
          std::max(1.0, std::ceil(window_dt / dt_limit - kStepCountEpsilon));
    }

    const int steps = static_cast<int>(
        std::min(required_steps_d, static_cast<double>(max_sub)));
    // Check the scheduled count against each fixed participant's own dt.
    // A lockstep component can also choose a count for a different dt.
    const bool fixed_step_mismatch =
        specs_[i].fixed_step && std::abs(window_dt / specs_[i].fixed_dt_s -
                                         steps) > kFixedStepCountTolerance;
    const bool hit_cap = required_steps_d > static_cast<double>(max_sub) ||
                         (specs_[i].fixed_step && fixed_window_cap_hit) ||
                         fixed_step_mismatch;

    ParticipantPlan p;
    p.participant_id = static_cast<int>(i);
    p.substeps = steps;
    p.step_dt_s = window_dt / static_cast<double>(steps);
    p.hit_substep_cap = hit_cap;
    p.intervals.reserve(static_cast<std::size_t>(steps));
    for (int s = 0; s < steps; ++s) {
      const double a =
          std::lerp(t_start_s, t_end_s,
                    static_cast<double>(s) / static_cast<double>(steps));
      const double b =
          std::lerp(t_start_s, t_end_s,
                    static_cast<double>(s + 1) / static_cast<double>(steps));
      p.intervals.push_back(TimeInterval{a, b});
    }
    if (hit_cap) plan.any_substep_cap_hit = true;
    plan.participants[i] = std::move(p);
  }

  return plan;
}

}  // namespace sim::sync
