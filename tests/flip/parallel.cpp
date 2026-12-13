#include "flip/parallel.hpp"

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <omp.h>
#include <ranges>
#include <vector>

TEST_CASE("Parallel ranges visit every element once with uneven and empty chunks", "[threading]") {
    omp_set_dynamic(0);
    for (int workers : {1, 4}) {
        omp_set_num_threads(workers);
        for (std::size_t count : {0, 1, 43}) {
            std::vector<int> visits(count);
            flip::parallel_for_each(visits, [](int &visits) { ++visits; });
            REQUIRE(std::ranges::all_of(visits, [](int visits) { return visits == 1; }));
        }
    }
}
