add_library(sim_mpi exchange.cpp)
target_link_libraries(sim_mpi PUBLIC sim_sync MPI::MPI_CXX)
