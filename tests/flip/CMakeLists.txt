target_sources(flip_tests PRIVATE
    chimera.cpp
    deposited_mass_projection.cpp
    diagnostics.cpp
    grid.cpp
    numerical_limits.cpp
    parallel.cpp
    piston_projection.cpp
    simulation.cpp
    vorticity.cpp
)
add_subdirectory(split)
