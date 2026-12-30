add_library(flip_core
    simulation.cpp
    transfer.cpp
    deposited_mass_projection.cpp
    plic.cpp
    vorticity.cpp
    chimera.cpp
)
target_link_libraries(flip_core PUBLIC sim OpenMP::OpenMP_CXX)

add_library(flip_piston_fixture
    piston_projection.cpp
)
target_link_libraries(flip_piston_fixture PUBLIC flip_core)

add_library(flip_split
    split/chimera_peer.cpp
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

foreach(target IN ITEMS flip_core flip_piston_fixture flip_split)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
        if(FLIP_NATIVE)
            target_compile_options(${target} PRIVATE -march=native)
        endif()
    endif()
endforeach()
