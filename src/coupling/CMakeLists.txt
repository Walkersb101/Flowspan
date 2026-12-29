add_library(sim_coupling_core
    world_coupler.cpp
)
target_link_libraries(sim_coupling_core PUBLIC sim)

add_library(sim_coupling_adapters
    adapters.cpp
)
target_link_libraries(sim_coupling_adapters PUBLIC sim_coupling_core flip_core lbm_core)

add_library(sim_coupling_wind_water
    wind_water.cpp
)
target_link_libraries(sim_coupling_wind_water PUBLIC flip_core lbm_core spray_core sim_sync)

add_library(sim_coupling INTERFACE)
target_link_libraries(sim_coupling INTERFACE
    sim_coupling_core
    sim_coupling_adapters
    sim_coupling_wind_water
)

foreach(target IN ITEMS sim_coupling_core sim_coupling_adapters sim_coupling_wind_water)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
        if(FLIP_NATIVE)
            target_compile_options(${target} PRIVATE -march=native)
        endif()
    endif()
endforeach()
