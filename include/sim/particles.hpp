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
    std::size_t size() const { return x.size(); }
    void resize(std::size_t count) {
        // Reserve first so an allocation failure leaves every component the same length.
        for (auto *component : {&x, &y, &z, &vx, &vy, &vz}) component->reserve(count);
        for (auto *component : {&x, &y, &z, &vx, &vy, &vz}) component->resize(count);
    }
    void validate() const {
        if (y.size() != size() || z.size() != size() || vx.size() != size() ||
            vy.size() != size() || vz.size() != size())
            throw std::invalid_argument("Particle component arrays must have equal lengths");
    }

    // Views borrow the columns and are invalidated by a resize.
    auto positions() const & {
        return std::views::zip(x, y, z);
    }
    auto positions() const && = delete;
};

} // namespace sim
