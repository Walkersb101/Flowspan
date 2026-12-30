target_sources(flip_tests PRIVATE metrics.cpp)
target_include_directories(flip_tests PRIVATE "${PROJECT_SOURCE_DIR}/apps/wave")

add_test(NAME wave_invalid_case COMMAND flip_wave invalid.csv unknown)
add_test(NAME wave_extra_arguments COMMAND flip_wave invalid.csv left extra)
set_tests_properties(wave_invalid_case wave_extra_arguments PROPERTIES WILL_FAIL TRUE)

if(FLIP_COVERAGE)
    set(_wave_mpi_timeout 360)
    set(_wave_multirate_timeout 360)
else()
    set(_wave_mpi_timeout 120)
    set(_wave_multirate_timeout 180)
endif()

if(FLIP_BUILD_MPI)
    include(mpi_driver.cmake)
    add_test(NAME mpi_split_wave
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:flip_mpi_wave> ${MPIEXEC_POSTFLAGS}
                all 4 --verify)
    set_tests_properties(mpi_split_wave PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=1" PROCESSORS 2 TIMEOUT ${_wave_mpi_timeout})
endif()

add_test(NAME multirate_wave_left COMMAND flip_multirate_wave left 2 3 1 1)
add_test(NAME multirate_wave_right COMMAND flip_multirate_wave right 5 3 1 1)
add_test(NAME multirate_wave_usage COMMAND flip_multirate_wave)
add_test(NAME multirate_wave_invalid_case COMMAND flip_multirate_wave unknown 2 3 1 1)
add_test(NAME multirate_wave_invalid_steps COMMAND flip_multirate_wave rest 0 3 1 1)
add_test(NAME multirate_wave_invalid_tolerance COMMAND flip_multirate_wave rest 2 3 1 1 0)
set_tests_properties(multirate_wave_left multirate_wave_right PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT ${_wave_multirate_timeout})
set_tests_properties(multirate_wave_usage multirate_wave_invalid_case
    multirate_wave_invalid_steps multirate_wave_invalid_tolerance PROPERTIES
    WILL_FAIL TRUE TIMEOUT 15)
add_test(NAME multirate_wave_reference COMMAND flip_multirate_wave --reference rest 2 1)
set_tests_properties(multirate_wave_reference PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=1"
    TIMEOUT 30)

add_test(NAME coupling_survey_test
    COMMAND python3 -m unittest tests/apps/wave/test_coupling_survey.py
    WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}")
set_tests_properties(coupling_survey_test PROPERTIES TIMEOUT 30)
