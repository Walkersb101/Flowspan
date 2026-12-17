#pragma once

#include <cstddef>
#include <ranges>
#include <stdexcept>
#include <vector>

namespace sim {

// Separate component arrays keep the inner loops contiguous for SIMD.
struct Particles {
  std::vector<float> x, y, z;
  std::vector<float> vx, vy, vz;
  // APIC affine velocity-gradient matrix C (rows c_u, c_v, c_w):
  //   row 0 (c_u = grad u): (c_ux, c_uy, c_uz)
  //   row 1 (c_v = grad v): (c_vx, c_vy, c_vz)
  //   row 2 (c_w = grad w): (c_wx, c_wy, c_wz)
  std::vector<float> c_ux, c_uy, c_uz;
  std::vector<float> c_vx, c_vy, c_vz;
  std::vector<float> c_wx, c_wy, c_wz;

  std::size_t size() const { return x.size(); }
  void clear() {
    for (auto *component : {&x, &y, &z, &vx, &vy, &vz, &c_ux, &c_uy, &c_uz,
                            &c_vx, &c_vy, &c_vz, &c_wx, &c_wy, &c_wz})
      component->clear();
  }
  void reserve(std::size_t count) {
    for (auto *component : {&x, &y, &z, &vx, &vy, &vz, &c_ux, &c_uy, &c_uz,
                            &c_vx, &c_vy, &c_vz, &c_wx, &c_wy, &c_wz})
      component->reserve(count);
  }
  void resize(std::size_t count) {
    // Reserve first so an allocation failure leaves every component the same
    // length.
    reserve(count);
    for (auto *component : {&x, &y, &z, &vx, &vy, &vz, &c_ux, &c_uy, &c_uz,
                            &c_vx, &c_vy, &c_vz, &c_wx, &c_wy, &c_wz})
      component->resize(count, 0.0f);
  }
  void ensure_affine_storage() {
    const std::size_t count = size();
    for (auto *component :
         {&c_ux, &c_uy, &c_uz, &c_vx, &c_vy, &c_vz, &c_wx, &c_wy, &c_wz})
      if (component->size() != count) component->resize(count, 0.0f);
  }
  void validate() const {
    const std::size_t count = size();
    if (y.size() != count || z.size() != count || vx.size() != count ||
        vy.size() != count || vz.size() != count)
      throw std::invalid_argument(
          "Particle component arrays must have equal lengths");
    const std::size_t affine_size = c_ux.size();
    if (affine_size != 0 && affine_size != count)
      throw std::invalid_argument(
          "Particle affine arrays must be empty or match particle count");
    for (const auto *component :
         {&c_uy, &c_uz, &c_vx, &c_vy, &c_vz, &c_wx, &c_wy, &c_wz})
      if (component->size() != affine_size)
        throw std::invalid_argument(
            "Particle affine arrays must have equal lengths");
  }

  // Views borrow the columns and are invalidated by a resize.
  auto positions() const & { return std::views::zip(x, y, z); }
  auto positions() const && = delete;
};

}  // namespace sim
