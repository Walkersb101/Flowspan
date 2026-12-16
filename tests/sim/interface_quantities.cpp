#include "sim/interface_quantities.hpp"

#include <catch2/catch_test_macros.hpp>

TEST_CASE("Kinematic pressure converts using the fluid density", "[sim]") {
  constexpr sim::PressureReference atmosphere{101325.0};
  constexpr sim::PressureSample water{0.5,
                                      {1.0, 0.0, 0.0},
                                      sim::pressure_difference_pa(2.0, 1000.0),
                                      atmosphere};
  REQUIRE(water.pressure_difference_pa == 2000.0);
  REQUIRE(water.reference.absolute_pa + water.pressure_difference_pa ==
          103325.0);
  REQUIRE(sim::pressure_difference_pa(1.0, 2000.0) ==
          water.pressure_difference_pa);
}
