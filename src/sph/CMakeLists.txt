add_library(sph_core
    solver.cpp
)
target_link_libraries(sph_core PUBLIC sim PRIVATE OpenMP::OpenMP_CXX)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(sph_core PRIVATE -Wall -Wextra -Wpedantic)
    if(FLIP_NATIVE)
        target_compile_options(sph_core PRIVATE -march=native)
    endif()
endif()
