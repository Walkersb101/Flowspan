target_sources(flip_tests PRIVATE
    chimera_peer.cpp
    timed_markers.cpp
    seam_projection.cpp
    multirate.cpp
    hydrostatic.cpp
    invalid_peer.cpp
    retry.cpp
    seam.cpp
    split.cpp
)

if(FLIP_BUILD_MPI)
    add_executable(flip_split_plic_mpi_tests plic_mpi.cpp)
    target_link_libraries(flip_split_plic_mpi_tests PRIVATE flip_split sim_mpi)
    add_test(NAME mpi_split_plic
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:flip_split_plic_mpi_tests> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(mpi_split_plic PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=1" PROCESSORS 2 TIMEOUT 60)
endif()
