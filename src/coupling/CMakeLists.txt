add_library(sim_coupling
    adapters.cpp
    wind_water.cpp
    world_coupler.cpp
)
target_link_libraries(sim_coupling PUBLIC flip_core lbm_core spray_core sim_sync)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(sim_coupling PRIVATE -Wall -Wextra -Wpedantic)
    if(FLIP_NATIVE)
        target_compile_options(sim_coupling PRIVATE -march=native)
    endif()
endif()
