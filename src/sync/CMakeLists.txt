add_library(sim_sync in_process.cpp step_exchange.cpp)
target_link_libraries(sim_sync PUBLIC sim PRIVATE Threads::Threads)
