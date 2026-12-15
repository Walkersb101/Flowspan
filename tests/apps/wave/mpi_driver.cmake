add_executable(flip_mpi_driver_tests mpi_driver.cpp)
target_include_directories(flip_mpi_driver_tests PRIVATE "${PROJECT_SOURCE_DIR}/apps/wave")
target_link_libraries(flip_mpi_driver_tests PRIVATE flip_split sim_mpi)

foreach(case IN ITEMS comparisons all single arguments extra size initial step init finalize rank thread batch unknown rss)
    set(ranks 2)
    if(case STREQUAL "size")
        set(ranks 1)
    endif()
    add_test(NAME mpi_driver_${case}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks}
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:flip_mpi_driver_tests> ${MPIEXEC_POSTFLAGS} ${case})
    set_tests_properties(mpi_driver_${case} PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=1" PROCESSORS ${ranks} TIMEOUT 120)
endforeach()
