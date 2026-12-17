add_executable(flip_chimera main.cpp)
target_link_libraries(flip_chimera PRIVATE flip_core)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(flip_chimera PRIVATE -Wall -Wextra -Wpedantic)
    if(FLIP_NATIVE)
        target_compile_options(flip_chimera PRIVATE -march=native)
    endif()
endif()

if(FLIP_BUILD_MPI)
    add_executable(flip_mpi_chimera mpi.cpp)
    target_link_libraries(flip_mpi_chimera PRIVATE flip_split sim_mpi)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(flip_mpi_chimera PRIVATE -Wall -Wextra -Wpedantic)
        if(FLIP_NATIVE)
            target_compile_options(flip_mpi_chimera PRIVATE -march=native)
        endif()
    endif()
    if(BUILD_TESTING)
        add_test(NAME mpi_chimera_ramp
                 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                         $<TARGET_FILE:flip_mpi_chimera> 25 0.01)
        set_tests_properties(mpi_chimera_ramp PROPERTIES TIMEOUT 30)
        add_test(NAME mpi_chimera_half_pipe
                 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 3
                         $<TARGET_FILE:flip_mpi_chimera> 100 0.01)
        set_tests_properties(mpi_chimera_half_pipe PROPERTIES TIMEOUT 60)
    endif()
endif()
