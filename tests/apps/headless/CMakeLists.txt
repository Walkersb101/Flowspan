find_package(Python3 REQUIRED COMPONENTS Interpreter)

add_test(
    NAME headless_and_blender_smoke
    COMMAND ${Python3_EXECUTABLE}
        "${CMAKE_CURRENT_SOURCE_DIR}/test_headless_smoke.py"
        "$<TARGET_FILE:flip_headless>"
        "${PROJECT_SOURCE_DIR}"
)
set_tests_properties(headless_and_blender_smoke PROPERTIES TIMEOUT 60)
