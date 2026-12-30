#pragma once

#include <memory>

#include "flip/split.hpp"

namespace flip {

struct MultirateWindowResult {
  bool accepted = false;
  int iterations = 0;
  std::array<std::size_t, 2> local_steps{};
  double duration_seconds = 0;
  double max_divergence = 0;
  // Maximum facewise jump in window-averaged specific pressure (m²/s²).
  double interface_pressure_residual = 0;
  double volume_m3 = 0;
  double volume_mismatch_m3 = 0;
  double pressure_impulse_n_s = 0;
  std::array<double, 3> advected_momentum_per_marker_mass{};
  std::size_t crossings = 0;
};

// In-process coupling on aligned grids. A rejected trial leaves the accepted
// time and both sets of owned markers intact.
class MultirateSimulation {
 public:
  explicit MultirateSimulation(int resolution = MacGrid::resolution);
  void set_transfer_mode(TransferMode mode);
  TransferMode transfer_mode() const { return domains[0]->transfer_mode(); }
  void initialize_volume_fraction(std::array<float, 3> box_min,
                                  std::array<float, 3> box_max);
  void initialize_volume_fraction(
      const std::function<double(double, double)> &surface_y);
  double total_volume() const {
    return domains[0]->owned_volume() + domains[1]->owned_volume();
  }
  void reset(const Particles &particles);
  MultirateWindowResult advance(double duration_seconds, double left_limit,
                                double right_limit, int max_iterations = 48,
                                double pressure_tolerance = 0.0015);
  // Retry from the same accepted state with shorter windows. The result
  // reports the duration actually accepted.
  MultirateWindowResult advance_with_retry(double duration_seconds,
                                           double left_limit,
                                           double right_limit,
                                           int max_iterations = 48,
                                           double pressure_tolerance = 0.0015);
  double time_seconds() const { return time; }
  const LocalDomain &domain(bool left) const { return *domains[!left]; }

 private:
  using Domains = std::array<std::unique_ptr<LocalDomain>, 2>;
  static void prepare_projection(LocalDomain &local, const LocalDomain &peer);
  Domains domains;
  double time = 0;
};

}  // namespace flip
