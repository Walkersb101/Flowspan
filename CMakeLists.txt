cmake_minimum_required(VERSION 3.24)
project(FlipFluid LANGUAGES C CXX)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
option(FLIP_BUILD_VIEWER "Build the interactive 3D viewer" ON)
option(FLIP_NATIVE "Optimize for this machine's CPU (binary is not portable)" OFF)
option(FLIP_SANITIZERS "Enable address and undefined behavior checks" OFF)

find_package(OpenMP REQUIRED COMPONENTS CXX)
add_library(flip_core src/simulation.cpp)
target_include_directories(flip_core PUBLIC include)
target_compile_features(flip_core PUBLIC cxx_std_20)
target_link_libraries(flip_core PUBLIC OpenMP::OpenMP_CXX)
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
    add_executable(flip_tests tests/core.cpp)
    target_link_libraries(flip_tests PRIVATE flip_core Catch2::Catch2WithMain)
    include(Catch)
    catch_discover_tests(flip_tests PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=4")
endif()
