#pragma once

#include <cstddef>
#include <span>
#include <vector>

namespace sim::sync {

enum class Stage {
  particles,
  velocity,
  pressure,
  convergence,
  migration,
  diagnostics
};

// A rendezvous with the opposite domain. Each side sends its own packed
// data and receives the peer's data for the same step, stage and iteration.
// Neither buffer is retained after the call. Payload sizes may differ.
struct Exchange {
  virtual ~Exchange() = default;
  virtual void swap(Stage stage, std::span<const std::byte> outgoing,
                    std::vector<std::byte> &incoming) = 0;
};

}  // namespace sim::sync
