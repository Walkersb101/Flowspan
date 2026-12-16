add_library(flip_core
    simulation.cpp
    transfer.cpp
    extrapolation.cpp
    projection.cpp
    deposited_mass_projection.cpp
    piston_projection.cpp
)
target_link_libraries(flip_core PUBLIC sim OpenMP::OpenMP_CXX)

add_library(flip_split
    split/halo.cpp
    split/local_domain.cpp
    split/seam_projection.cpp
    split/timed_markers.cpp
    split/multirate.cpp
    split/markers.cpp
    split/projection.cpp
    split/split_simulation.cpp
)
target_link_libraries(flip_split PUBLIC flip_core sim_sync)
target_compile_definitions(flip_split PUBLIC FLIP_PRESSURE_BATCH=${FLIP_PRESSURE_BATCH})

foreach(target IN ITEMS flip_core flip_split)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
        if(FLIP_NATIVE)
            target_compile_options(${target} PRIVATE -march=native)
        endif()
    endif()
endforeach()
