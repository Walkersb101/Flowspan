add_executable(flip_headless headless.cpp)
target_link_libraries(flip_headless PRIVATE flip_core sim_sync)

add_executable(flip_wave wave.cpp)
target_link_libraries(flip_wave PRIVATE flip_split)

if(FLIP_BUILD_MPI)
    add_executable(flip_mpi_wave mpi_wave.cpp)
    target_link_libraries(flip_mpi_wave PRIVATE flip_split sim_mpi)
endif()

if(FLIP_BUILD_VIEWER)
    include(../cmake/Viewer.cmake)
    add_executable(flip_viewer viewer.cpp)
    target_link_libraries(flip_viewer PRIVATE flip_core flip_ui)
endif()
