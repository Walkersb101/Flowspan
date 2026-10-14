cmake_minimum_required(VERSION 3.24)
project(FlipFluid LANGUAGES C CXX)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
option(FLIP_NATIVE "Optimize for this machine's CPU (binary is not portable)" OFF)

find_package(OpenMP REQUIRED COMPONENTS CXX)
add_library(flip_core src/simulation.cpp)
target_include_directories(flip_core PUBLIC include)
target_compile_features(flip_core PUBLIC cxx_std_20)
target_link_libraries(flip_core PUBLIC OpenMP::OpenMP_CXX)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(flip_core PRIVATE -Wall -Wextra -Wpedantic)
    if(FLIP_NATIVE)
        target_compile_options(flip_core PRIVATE -march=native)
    endif()
endif()

add_executable(flip_headless src/headless.cpp)
target_link_libraries(flip_headless PRIVATE flip_core)


include(CTest)
if(BUILD_TESTING)
    add_executable(flip_tests tests/core.cpp)
    target_link_libraries(flip_tests PRIVATE flip_core)
    add_test(NAME core COMMAND flip_tests)
    set_tests_properties(core PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=4")
endif()
