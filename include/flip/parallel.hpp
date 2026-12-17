#pragma once

#include <omp.h>

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <ranges>

namespace flip {

// Minimum particle/cell counts before spawning OpenMP threads, avoiding barrier
// overhead on small-to-medium grids (<= 32^3).
inline constexpr std::size_t parallel_particle_threshold = 65536;
inline constexpr std::size_t parallel_scatter_threshold = 65536;
inline constexpr std::size_t parallel_cell_threshold = 65536;

template <std::ranges::random_access_range Range, class Operation>
  requires std::ranges::sized_range<Range>
void parallel_for_each(Range &&values, Operation operation) {
  const auto count = static_cast<std::size_t>(std::ranges::size(values));
#pragma omp parallel
  {
    const auto workers = static_cast<std::size_t>(omp_get_num_threads());
    const auto worker = static_cast<std::size_t>(omp_get_thread_num());
    const auto chunk = count / workers;
    const auto remainder = count % workers;
    const auto first = worker * chunk + std::min(worker, remainder);
    const auto last = first + chunk + (worker < remainder);
    auto begin = std::ranges::begin(values);
    // A counted sentinel keeps zipped loops vectorizable.
    auto chunk_values = std::ranges::subrange(
        std::counted_iterator(begin + first, last - first),
        std::default_sentinel);
    std::ranges::for_each(chunk_values, operation);
  }
}

}  // namespace flip
