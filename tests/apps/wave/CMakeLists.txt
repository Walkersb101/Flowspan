target_sources(flip_tests PRIVATE metrics.cpp)
target_include_directories(flip_tests PRIVATE "${PROJECT_SOURCE_DIR}/apps/wave")

add_test(NAME wave_invalid_case COMMAND flip_wave invalid.csv unknown)
add_test(NAME wave_extra_arguments COMMAND flip_wave invalid.csv left extra)
set_tests_properties(wave_invalid_case wave_extra_arguments PROPERTIES WILL_FAIL TRUE)

if(FLIP_BUILD_MPI)
    include(mpi_driver.cmake)
    add_test(NAME mpi_split_wave
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:flip_mpi_wave> ${MPIEXEC_POSTFLAGS}
                all 4 --verify)
    set_tests_properties(mpi_split_wave PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=1" PROCESSORS 2 TIMEOUT 120)
endif()
