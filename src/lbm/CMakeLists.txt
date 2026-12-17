add_library(lbm_core
    solver.cpp
    nested.cpp
    peer.cpp
)
target_link_libraries(lbm_core PUBLIC sim OpenMP::OpenMP_CXX)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(lbm_core PRIVATE -Wall -Wextra -Wpedantic)
    if(FLIP_NATIVE)
        target_compile_options(lbm_core PRIVATE -march=native)
    endif()
endif()
