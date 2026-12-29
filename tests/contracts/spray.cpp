#include "spray/spray.hpp"

#include "spray/mist_field.hpp"
#include "spray/whitewater.hpp"

int main() {
  spray::SprayParticles particles;
  return particles.size() == 0 ? 0 : 1;
}
