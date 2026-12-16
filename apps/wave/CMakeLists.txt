add_executable(flip_wave local.cpp)
target_link_libraries(flip_wave PRIVATE flip_split)
add_executable(flip_multirate_wave multirate.cpp)
target_link_libraries(flip_multirate_wave PRIVATE flip_split)

if(FLIP_BUILD_MPI)
    add_executable(flip_mpi_wave mpi.cpp)
    target_link_libraries(flip_mpi_wave PRIVATE flip_split sim_mpi)
endif()
