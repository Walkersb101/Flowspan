#include "sync/time_coordinator.hpp"
#include "sync/window_schedule.hpp"

int main() {
  sim::sync::TimeCoordinator coordinator;
  (void)coordinator.participant_count();
  return 0;
}
