#pragma once

#include <cstdint>
#include <functional>

#include "flip/exchange.hpp"
#include "flip/simulation.hpp"

namespace flip {

// Maximum double counts carried in split-domain MPI exchange packets.
inline constexpr std::size_t split_convergence_doubles = 5;
inline constexpr std::size_t split_diagnostics_doubles = 7;

// One half of the unit tank. Positions are in world coordinates, and the
// right domain owns particles on the seam. IDs retain the initial input order.
class LocalDomain {
 public:
  explicit LocalDomain(bool left, int resolution = MacGrid::resolution);
  int resolution() const { return simulation.grid.cells.ny; }
  void set_transfer_mode(TransferMode mode) { simulation.transfer_mode = mode; }
  TransferMode transfer_mode() const { return simulation.transfer_mode; }
  void initialize_volume_fraction(std::array<float, 3> box_min,
                                  std::array<float, 3> box_max);
  void initialize_volume_fraction(
      const std::function<double(double, double)> &surface_y);
  const Field3D &volume_fraction() const {
    return simulation.grid.volume_fraction;
  }
  double owned_volume() const;
  void reset(const sim::Particles &global);
  // Both peers call step with the same dt and an exchange for this pair.
  void step(float dt, Exchange &exchange);
  const sim::Particles &particles() const { return simulation.particles; }
  const std::vector<std::uint64_t> &ids() const { return particle_ids; }

  int pressure_exchanges() const { return last_exchanges; }
  // Peak wet/wet normal velocity discrepancy before copying the owner value.
  double flux_mismatch() const { return last_mismatch; }
  double max_divergence() const { return last_max_divergence; }  // inverse time
  double volume_flux() const {
    return last_volume_flux;
  }  // positive to the right
  double pressure_impulse() const {
    return last_pressure_impulse;
  }  // x impulse on right, unit density
  // Signed particle momentum crossing during advection, per unit marker mass.
  const std::array<double, 3> &advected_momentum() const {
    return last_advected_momentum;
  }

 private:
  friend class MultirateSimulation;
  bool is_left;
  Simulation simulation;
  std::vector<std::uint64_t> particle_ids;
  std::uint64_t step_index = 0;
  int last_exchanges = 0;
  double last_mismatch = 0;
  double last_max_divergence = 0;
  double last_volume_flux = 0;
  double last_pressure_impulse = 0;
  std::array<double, 3> last_advected_momentum{};
};

// The in-process driver runs the same two endpoints as a distributed driver.
class SplitSimulation {
 public:
  explicit SplitSimulation(int resolution = MacGrid::resolution);
  void set_transfer_mode(TransferMode mode);
  TransferMode transfer_mode() const { return left_domain.transfer_mode(); }
  void initialize_volume_fraction(std::array<float, 3> box_min,
                                  std::array<float, 3> box_max);
  void initialize_volume_fraction(
      const std::function<double(double, double)> &surface_y);
  double total_volume() const {
    return left_domain.owned_volume() + right_domain.owned_volume();
  }
  void reset(const sim::Particles &particles);
  void step(float dt);
  const LocalDomain &domain(bool left) const {
    return left ? left_domain : right_domain;
  }
  const sim::Particles &left() const { return left_domain.particles(); }
  const sim::Particles &right() const { return right_domain.particles(); }

  int pressure_exchanges() const { return left_domain.pressure_exchanges(); }
  double flux_mismatch() const { return left_domain.flux_mismatch(); }
  double max_divergence() const { return left_domain.max_divergence(); }
  double volume_flux() const { return left_domain.volume_flux(); }
  double pressure_impulse() const { return left_domain.pressure_impulse(); }
  const std::array<double, 3> &advected_momentum() const {
    return left_domain.advected_momentum();
  }

 private:
  LocalDomain left_domain, right_domain;
};

}  // namespace flip
