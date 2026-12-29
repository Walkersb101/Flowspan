find_package(Python3 REQUIRED COMPONENTS Interpreter)

add_test(
    NAME headless_and_blender_smoke
    COMMAND ${Python3_EXECUTABLE}
        "${CMAKE_CURRENT_SOURCE_DIR}/test_headless_smoke.py"
        "$<TARGET_FILE:flip_headless>"
        "${PROJECT_SOURCE_DIR}"
        "${FLIP_ENABLE_TELEMETRY}"
)
set_tests_properties(headless_and_blender_smoke PROPERTIES
    TIMEOUT 60
    ENVIRONMENT "OMP_NUM_THREADS=${FLIP_TEST_OMP_THREADS}"
)
