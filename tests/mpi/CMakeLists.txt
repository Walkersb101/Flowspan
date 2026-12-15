add_executable(mpi_exchange_tests exchange.cpp)
target_link_libraries(mpi_exchange_tests PRIVATE sim_mpi)
add_test(NAME mpi_exchange
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:mpi_exchange_tests> ${MPIEXEC_POSTFLAGS})
set_tests_properties(mpi_exchange PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=1" PROCESSORS 2 TIMEOUT 120)
