cmake_minimum_required(VERSION 3.24)
project(FlipFluid LANGUAGES C CXX)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
option(FLIP_BUILD_VIEWER "Build the interactive 3D viewer" ON)
option(FLIP_BUILD_MPI "Build the two-rank split-tank benchmark" OFF)
option(FLIP_NATIVE "Optimize for this machine's CPU (binary is not portable)" OFF)
option(FLIP_SANITIZERS "Enable address and undefined behavior checks" OFF)

set(FLIP_PRESSURE_BATCH "1" CACHE STRING "Red-black sweeps between pressure exchanges")
set_property(CACHE FLIP_PRESSURE_BATCH PROPERTY STRINGS 1 2 4 8)
if(NOT FLIP_PRESSURE_BATCH MATCHES "^(1|2|4|8)$")
    message(FATAL_ERROR "FLIP_PRESSURE_BATCH must be 1, 2, 4 or 8")
endif()

find_package(OpenMP REQUIRED COMPONENTS CXX)
find_package(Threads REQUIRED)
add_library(flip_core src/simulation.cpp src/projection.cpp src/transfer.cpp src/split.cpp)
target_sources(flip_core PRIVATE src/piston_projection.cpp)
target_include_directories(flip_core PUBLIC include)
target_compile_features(flip_core PUBLIC cxx_std_23)
target_compile_definitions(flip_core PUBLIC FLIP_PRESSURE_BATCH=${FLIP_PRESSURE_BATCH})
target_link_libraries(flip_core PUBLIC OpenMP::OpenMP_CXX Threads::Threads)
if(FLIP_SANITIZERS)
    if(NOT CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        message(FATAL_ERROR "FLIP_SANITIZERS requires GCC or Clang")
    endif()
    target_compile_options(flip_core PUBLIC -fsanitize=address,undefined -fno-omit-frame-pointer)
    target_link_options(flip_core PUBLIC -fsanitize=address,undefined)
endif()
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(flip_core PRIVATE -Wall -Wextra -Wpedantic)
    if(FLIP_NATIVE)
        target_compile_options(flip_core PRIVATE -march=native)
    endif()
endif()

add_executable(flip_headless src/headless.cpp)
target_link_libraries(flip_headless PRIVATE flip_core)

add_executable(flip_wave src/wave.cpp)
target_link_libraries(flip_wave PRIVATE flip_core)

if(FLIP_BUILD_MPI)
    find_package(MPI REQUIRED COMPONENTS CXX)
    add_executable(flip_mpi_wave src/mpi_wave.cpp)
    target_link_libraries(flip_mpi_wave PRIVATE flip_core MPI::MPI_CXX)
endif()

if(FLIP_BUILD_VIEWER)
    include(FetchContent)
    find_package(raylib 5.5 QUIET)
    if(NOT raylib_FOUND)
        set(BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
        set(GLFW_BUILD_WAYLAND OFF CACHE BOOL "" FORCE)
        FetchContent_Declare(raylib
            GIT_REPOSITORY https://github.com/raysan5/raylib.git
            GIT_TAG 5.5
            GIT_SHALLOW TRUE)
        FetchContent_MakeAvailable(raylib)
    endif()
    FetchContent_Declare(imgui
        GIT_REPOSITORY https://github.com/ocornut/imgui.git
        GIT_TAG v1.92.7
        GIT_SHALLOW TRUE)
    FetchContent_Declare(rlimgui
        GIT_REPOSITORY https://github.com/raylib-extras/rlImGui.git
        GIT_TAG Raylib_5_5
        GIT_SHALLOW TRUE)
    FetchContent_MakeAvailable(imgui rlimgui)
    add_library(flip_ui STATIC
        ${imgui_SOURCE_DIR}/imgui.cpp
        ${imgui_SOURCE_DIR}/imgui_draw.cpp
        ${imgui_SOURCE_DIR}/imgui_tables.cpp
        ${imgui_SOURCE_DIR}/imgui_widgets.cpp
        ${imgui_SOURCE_DIR}/imgui_demo.cpp
        ${rlimgui_SOURCE_DIR}/rlImGui.cpp)
    target_include_directories(flip_ui PUBLIC ${imgui_SOURCE_DIR} ${rlimgui_SOURCE_DIR})
    target_compile_features(flip_ui PUBLIC cxx_std_20)
    target_compile_definitions(flip_ui PUBLIC NO_FONT_AWESOME)
    target_link_libraries(flip_ui PUBLIC raylib)
    add_executable(flip_viewer src/viewer.cpp)
    target_link_libraries(flip_viewer PRIVATE flip_core flip_ui)
endif()

include(CTest)
if(BUILD_TESTING)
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
    add_executable(flip_tests tests/core.cpp tests/split.cpp tests/split_hydrostatic.cpp tests/seam.cpp)
    target_link_libraries(flip_tests PRIVATE flip_core Catch2::Catch2WithMain)
    include(Catch)
    catch_discover_tests(flip_tests PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=4")
endif()
