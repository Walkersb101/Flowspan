#include <omp.h>

#include <cmath>
#include <stdexcept>

#include "flip/split.hpp"
#include "sync/in_process.hpp"

namespace flip {

SplitSimulation::SplitSimulation(int resolution)
    : left_domain(true, resolution), right_domain(false, resolution) {}

void SplitSimulation::set_transfer_mode(TransferMode mode) {
  left_domain.set_transfer_mode(mode);
  right_domain.set_transfer_mode(mode);
}

void SplitSimulation::initialize_volume_fraction(std::array<float, 3> box_min,
                                                 std::array<float, 3> box_max) {
  left_domain.initialize_volume_fraction(box_min, box_max);
  right_domain.initialize_volume_fraction(box_min, box_max);
}

void SplitSimulation::initialize_volume_fraction(
    const std::function<double(double, double)> &surface_y) {
  left_domain.initialize_volume_fraction(surface_y);
  right_domain.initialize_volume_fraction(surface_y);
}

void SplitSimulation::reset(const Particles &particles) {
  left_domain.reset(particles);
  right_domain.reset(particles);
}

void SplitSimulation::step(float dt) {
  if (!std::isfinite(dt) || dt <= 0)
    throw std::invalid_argument("Time step must be finite and positive");

  const int workers = omp_get_max_threads();
  const int dynamic = omp_get_dynamic();
  sim::sync::run_in_process(
      [&](Exchange &exchange) { left_domain.step(dt, exchange); },
      [&](Exchange &exchange) {
        omp_set_num_threads(workers);
        omp_set_dynamic(dynamic);
        right_domain.step(dt, exchange);
      });
}

}  // namespace flip
