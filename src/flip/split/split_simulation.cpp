#include "flip/split.hpp"
#include "sync/in_process.hpp"

#include <cmath>
#include <omp.h>
#include <stdexcept>

namespace flip {

SplitSimulation::SplitSimulation() : left_domain(true), right_domain(false) {}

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

} // namespace flip
