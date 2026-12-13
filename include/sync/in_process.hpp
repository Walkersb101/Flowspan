#pragma once

#include <functional>

#include "sync/exchange.hpp"

namespace sim::sync {

// Runs the left endpoint on the caller and the right on a worker thread.
void run_in_process(const std::function<void(Exchange &)> &left_endpoint,
                    const std::function<void(Exchange &)> &right_endpoint);

}  // namespace sim::sync
