if(FLIP_BUILD_MPI)
    add_executable(lbm_mpi_poiseuille mpi.cpp)
    target_link_libraries(lbm_mpi_poiseuille PRIVATE lbm_core sim_mpi)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(lbm_mpi_poiseuille PRIVATE -Wall -Wextra -Wpedantic)
        if(FLIP_NATIVE)
            target_compile_options(lbm_mpi_poiseuille PRIVATE -march=native)
        endif()
    endif()
    if(BUILD_TESTING)
        add_test(NAME mpi_lbm_poiseuille_np2
                 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                         $<TARGET_FILE:lbm_mpi_poiseuille> 100)
        set_tests_properties(mpi_lbm_poiseuille_np2 PROPERTIES TIMEOUT 30)
        add_test(NAME mpi_lbm_poiseuille_np4
                 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4
                         $<TARGET_FILE:lbm_mpi_poiseuille> 100)
        set_tests_properties(mpi_lbm_poiseuille_np4 PROPERTIES TIMEOUT 30)
    endif()
endif()
