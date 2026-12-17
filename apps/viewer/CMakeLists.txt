include(dependencies.cmake)
add_executable(flip_viewer main.cpp)
target_link_libraries(flip_viewer PRIVATE sim_coupling flip_ui)
