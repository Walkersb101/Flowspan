#pragma once

#include <algorithm>
#include <cstddef>
#include <omp.h>
#include <ranges>

namespace flip {

template <class Operation> void parallel_for(std::size_t count, Operation operation) {
#pragma omp parallel
    {
        const auto workers = static_cast<std::size_t>(omp_get_num_threads());
        const auto worker = static_cast<std::size_t>(omp_get_thread_num());
        const auto chunk = count / workers;
        const auto remainder = count % workers;
        const auto first = worker * chunk + std::min(worker, remainder);
        const auto last = first + chunk + (worker < remainder);
        std::ranges::for_each(std::views::iota(first, last), operation);
    }
}

} // namespace flip
