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

add_executable(flip_tests)
add_subdirectory(sim)
add_subdirectory(sync)
add_subdirectory(flip)
add_subdirectory(lbm)
add_subdirectory(sph)
add_subdirectory(spray)
add_subdirectory(coupling)
add_subdirectory(contracts)
add_subdirectory(apps)
if(FLIP_BUILD_MPI)
    add_subdirectory(mpi)
endif()

target_link_libraries(flip_tests PRIVATE flip_split sph_core sim_coupling Catch2::Catch2WithMain)
include(Catch)
set(FLIP_TEST_OMP_THREADS "4" CACHE STRING "Default OpenMP team size for Catch2 tests")
if(FLIP_COVERAGE OR CMAKE_BUILD_TYPE STREQUAL "Debug")
    set(FLIP_TEST_TIMEOUT 0)
else()
    set(FLIP_TEST_TIMEOUT 180)
endif()
catch_discover_tests(flip_tests PROPERTIES
    TIMEOUT ${FLIP_TEST_TIMEOUT}
    ENVIRONMENT "OMP_NUM_THREADS=${FLIP_TEST_OMP_THREADS}"
)
