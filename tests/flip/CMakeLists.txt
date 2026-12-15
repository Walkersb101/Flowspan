target_sources(flip_tests PRIVATE
    diagnostics.cpp
    grid.cpp
    numerical_limits.cpp
    parallel.cpp
    piston_projection.cpp
    simulation.cpp
)
add_subdirectory(split)
