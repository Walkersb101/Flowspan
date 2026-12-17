include(dependencies.cmake)
add_executable(flip_viewer main.cpp)
target_link_libraries(flip_viewer PRIVATE flip_core lbm_core flip_ui)
