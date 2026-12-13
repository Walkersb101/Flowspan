#pragma once

namespace flip {

// One red-black sweep propagates information through two cell layers.
// Stop at every eighth sweep for the shared residual check.
inline constexpr int pressure_batch = FLIP_PRESSURE_BATCH;
static_assert(pressure_batch == 1 || pressure_batch == 2 ||
              pressure_batch == 4 || pressure_batch == 8);

}  // namespace flip
