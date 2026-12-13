if(FLIP_BUILD_MPI)
    add_test(NAME mpi_split_wave
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:flip_mpi_wave> ${MPIEXEC_POSTFLAGS}
                all 4 --verify)
    set_tests_properties(mpi_split_wave PROPERTIES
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
    flip/diagnostics.cpp
    flip/grid.cpp
    flip/parallel.cpp
    flip/piston_projection.cpp
    flip/simulation.cpp
    flip/split/hydrostatic.cpp
    flip/split/seam.cpp
    flip/split/split.cpp
    sim/piston.cpp
    sim/sampling.cpp
    sync/time_window.cpp
)
target_link_libraries(flip_tests PRIVATE flip_split Catch2::Catch2WithMain)
include(Catch)
catch_discover_tests(flip_tests PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=4")
