if(FLIP_BUILD_MPI)
    include(mpi/driver.cmake)
    add_executable(mpi_exchange_tests mpi/exchange.cpp)
    target_link_libraries(mpi_exchange_tests PRIVATE sim_mpi)
    add_test(NAME mpi_exchange
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:mpi_exchange_tests> ${MPIEXEC_POSTFLAGS})
    add_test(NAME mpi_split_wave
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:flip_mpi_wave> ${MPIEXEC_POSTFLAGS}
                all 4 --verify)
    set_tests_properties(mpi_exchange mpi_split_wave PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=1" PROCESSORS 2 TIMEOUT 120)
endif()
find_package(Catch2 3 QUIET)
if(NOT Catch2_FOUND)
    include(FetchContent)
    FetchContent_Declare(Catch2
        GIT_REPOSITORY https://github.com/catchorg/Catch2.git
        GIT_TAG v3.16.1
        GIT_SHALLOW TRUE)
    FetchContent_MakeAvailable(Catch2)
    list(APPEND CMAKE_MODULE_PATH ${catch2_SOURCE_DIR}/extras)
endif()

add_executable(flip_tests
    apps/wave_metrics.cpp
    flip/diagnostics.cpp
    flip/grid.cpp
    flip/numerical_limits.cpp
    flip/split/invalid_peer.cpp
    flip/parallel.cpp
    flip/piston_projection.cpp
    flip/simulation.cpp
    flip/split/hydrostatic.cpp
    flip/split/seam.cpp
    flip/split/split.cpp
    sim/piston.cpp
    sim/sampling.cpp
    flip/split/retry.cpp
    sync/exchange.cpp
    sync/time_window.cpp
)
target_link_libraries(flip_tests PRIVATE flip_split Catch2::Catch2WithMain)
include(Catch)
catch_discover_tests(flip_tests PROPERTIES TIMEOUT 180 ENVIRONMENT "OMP_NUM_THREADS=4")

if(FLIP_BUILD_VIEWER)
    add_subdirectory(viewer)
endif()

add_test(NAME wave_invalid_case COMMAND flip_wave invalid.csv unknown)
add_test(NAME wave_extra_arguments COMMAND flip_wave invalid.csv left extra)
set_tests_properties(wave_invalid_case wave_extra_arguments PROPERTIES WILL_FAIL TRUE)
