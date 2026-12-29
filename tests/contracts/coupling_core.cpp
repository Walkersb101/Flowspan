#include "coupling/world_coupler.hpp"

int main() {
  coupling::WorldCoupler coupler;
  coupling::VelocityAccumulator accum;
  accum.add(coupling::VelocityResponse{});
  return (coupler.field_count() == 0 && !accum.response().valid) ? 0 : 1;
}
