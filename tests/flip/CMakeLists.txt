target_sources(flip_tests PRIVATE
    apic.cpp
    chimera.cpp
    deposited_mass_projection.cpp
    diagnostics.cpp
    grid.cpp
    numerical_limits.cpp
    parallel.cpp
    piston_projection.cpp
    plic.cpp
    simulation.cpp
    vorticity.cpp
)
target_link_libraries(flip_tests PRIVATE flip_piston_fixture)
add_subdirectory(split)
