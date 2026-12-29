# Compile/link smoke tests verifying each public target is self-contained.
function(add_contract_smoke target link_lib source)
    add_executable(${target} ${source})
    target_link_libraries(${target} PRIVATE ${link_lib})
    set_target_properties(${target} PROPERTIES
        RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
    )
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
    endif()
endfunction()

add_contract_smoke(contract_sim sim sim.cpp)
add_contract_smoke(contract_sync sim_sync sync.cpp)
add_contract_smoke(contract_flip flip_core flip.cpp)
add_contract_smoke(contract_lbm lbm_core lbm.cpp)
add_contract_smoke(contract_sph sph_core sph.cpp)
add_contract_smoke(contract_spray spray_core spray.cpp)
add_contract_smoke(contract_coupling_core sim_coupling_core coupling_core.cpp)
add_contract_smoke(contract_coupling_adapters sim_coupling_adapters coupling_adapters.cpp)
add_contract_smoke(contract_coupling_wind_water sim_coupling_wind_water coupling_wind_water.cpp)
