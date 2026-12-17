# Build the actual application entry point with a test-only name so the test
# can run it repeatedly in one process with a fresh script each time.
add_library(flip_viewer_entry OBJECT "${PROJECT_SOURCE_DIR}/apps/viewer/main.cpp")
target_compile_definitions(flip_viewer_entry PRIVATE main=flip_viewer_main)
target_link_libraries(flip_viewer_entry PRIVATE flip_core lbm_core)

add_executable(flip_viewer_tests viewer.cpp)
target_link_libraries(flip_viewer_tests PRIVATE flip_viewer_entry flip_core lbm_core)
# Use the production declarations. All UI symbols must resolve to test fakes.
foreach(target IN ITEMS flip_viewer_entry flip_viewer_tests)
    target_include_directories(${target} SYSTEM PRIVATE
        $<TARGET_PROPERTY:flip_ui,INTERFACE_INCLUDE_DIRECTORIES>)
endforeach()
add_test(NAME viewer_interactions COMMAND flip_viewer_tests)
set_tests_properties(viewer_interactions PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 60)
