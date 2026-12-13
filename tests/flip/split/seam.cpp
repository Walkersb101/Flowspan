#include "flip/simulation.hpp"
#include "flip/split.hpp"

#include <catch2/catch_test_macros.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace {

sim::Particles asymmetric_motion(float translation) {
    sim::Particles particles;
    // Two separated streams cross in opposite directions. Within each stream,
    // overlapping transfer stencils see interleaved left/right particle IDs.
    // None of the coordinates is aligned with a grid face or cell center.
    for (int stream = 0; stream < 2; ++stream)
        for (int k = 0; k < 2; ++k)
            for (int j = 0; j < 3; ++j)
                for (int i = 0; i < 2; ++i) {
                    const auto id = particles.size();
                    particles.resize(id + 1);
                    particles.x[id] = 0.4931f + 0.0143f * i + translation;
                    particles.y[id] = 0.3127f + 0.2813f * stream + 0.0121f * j;
                    particles.z[id] = 0.4239f + 0.0167f * k + 0.0023f * j;
                    particles.vx[id] = (stream == 0 ? 1.37f : -1.19f) +
                                       0.031f * j - 0.023f * k + 0.017f * i;
                    particles.vy[id] = 0.173f - 0.047f * stream + 0.021f * k;
                    particles.vz[id] = -0.231f + 0.037f * j + 0.019f * i;
                }
    return particles;
}

void check_by_id(const flip::SplitSimulation &split, const sim::Particles &reference,
                 int step) {
    std::vector<bool> seen(reference.size(), false);
    const std::array<const std::vector<float> sim::Particles::*, 6> components{
        &sim::Particles::x, &sim::Particles::y, &sim::Particles::z,
        &sim::Particles::vx, &sim::Particles::vy, &sim::Particles::vz};
    constexpr std::array names{"x", "y", "z", "vx", "vy", "vz"};
    for (bool left : {true, false}) {
        const auto &domain = split.domain(left);
        const auto &particles = domain.particles();
        const auto &ids = domain.ids();
        REQUIRE(ids.size() == particles.size());
        REQUIRE_NOTHROW(particles.validate());
        for (std::size_t local = 0; local < particles.size(); ++local) {
            const std::uint64_t id = ids[local];
            CAPTURE(step, left, local, id);
            REQUIRE(id < reference.size());
            REQUIRE_FALSE(seen[id]);
            seen[id] = true;
            CHECK((particles.x[local] < 0.5f) == left);
            for (std::size_t component = 0; component < components.size(); ++component) {
                INFO("component = " << names[component]);
                // Exact float equality is intentional: tolerances can hide a
                // changed accumulation order or a different pressure solve.
                CHECK((particles.*components[component])[local] ==
                      (reference.*components[component])[id]);
            }
        }
    }
    for (std::size_t id = 0; id < seen.size(); ++id) {
        CAPTURE(step, id);
        CHECK(seen[id]);
    }
}

} // namespace

TEST_CASE("Split motion matches unsplit exactly by stable particle ID", "[split][seam]") {
    float translation = 0;
    bool crossing_case = false;
    SECTION("asymmetric streams crossing the seam") { crossing_case = true; }
    // Whole-cell translations preserve the subcell offsets of the seam case.
    SECTION("off-seam control in the left domain") { translation = -0.21875f; }
    SECTION("off-seam control in the right domain") { translation = 0.21875f; }

    const auto initial = asymmetric_motion(translation);
    flip::Simulation reference;
    reference.particles = initial;
    flip::SplitSimulation split;
    split.reset(initial);
    check_by_id(split, reference.particles, 0);

    bool crossed_right = false, crossed_left = false;
    constexpr float dt = 0.008f;
    for (int step = 1; step <= 6; ++step) {
        reference.step(dt);
        split.step(dt);
        check_by_id(split, reference.particles, step);
        for (std::size_t id = 0; id < initial.size(); ++id) {
            crossed_right |= initial.x[id] < 0.5f && reference.particles.x[id] >= 0.5f;
            crossed_left |= initial.x[id] >= 0.5f && reference.particles.x[id] < 0.5f;
        }
    }
    if (crossing_case) {
        CHECK(crossed_right);
        CHECK(crossed_left);
    } else {
        CHECK_FALSE(crossed_right);
        CHECK_FALSE(crossed_left);
    }
}

TEST_CASE("Pressure halos match the whole tank at walls and wet-dry transitions", "[split][seam]") {
    // The sloping surface intersects both halo layers and the back wall.
    // Vary the divergence in all three directions to exercise both colours.
    constexpr int n = flip::MacGrid::resolution;
    constexpr float h = flip::MacGrid::spacing;
    sim::Particles initial;
    for (int k = 0; k < n; ++k)
        for (int i = n / 2 - 4; i < n / 2 + 4; ++i)
            for (int j = 0; j < 3 + (i - n / 2 + 4 + k % 3) / 2; ++j) {
                initial.x.push_back((i + 0.5f) * h);
                initial.y.push_back((j + 0.5f) * h);
                initial.z.push_back((k + 0.5f) * h);
                initial.vx.push_back(0.04f * (n / 2 - i));
                initial.vy.push_back(-0.03f * j);
                initial.vz.push_back(0.02f * (k % 5 - 2));
            }
    flip::Simulation whole;
    whole.particles = initial;
    flip::SplitSimulation split;
    split.reset(initial);
    for (int step = 1; step <= 3; ++step) {
        whole.step(1.0f / 240);
        split.step(1.0f / 240);
        REQUIRE(split.flux_mismatch() == 0);
        check_by_id(split, whole.particles, step);
    }
}

TEST_CASE("Connected liquid matches across the seam and both end walls", "[split][seam]") {
    constexpr int n = flip::MacGrid::resolution;
    constexpr float h = flip::MacGrid::spacing;
    sim::Particles initial;
    // Every x column has a wet bottom cell, so this is one connected body
    // from wall to wall. The varying height exposes wet/dry faces in both
    // pressure halo columns on each side of the seam.
    for (int k = 0; k < 6; ++k)
        for (int i = 0; i < n; ++i) {
            const int height = 2 + (5 * i + 3 * k + i * k % 3) % 4;
            for (int j = 0; j < height; ++j) {
                initial.x.push_back((i + 0.5f) * h);
                initial.y.push_back((j + 0.5f) * h);
                initial.z.push_back((k + 0.5f) * h);
                initial.vx.push_back(0.012f * (i % 7 - 3) +
                                     (i < 2 ? -0.17f + 0.02f * j : 0) +
                                     (i >= n - 2 ? 0.15f - 0.018f * k : 0));
                initial.vy.push_back(0.009f * (2 * j - k) +
                                     (i < 2 ? 0.07f : 0) -
                                     (i >= n - 2 ? 0.06f : 0));
                initial.vz.push_back(0.011f * (k - i % 5) +
                                     (i < 2 ? -0.05f : 0) +
                                     (i >= n - 2 ? 0.04f : 0));
            }
        }

    flip::Simulation whole;
    whole.particles = initial;
    flip::SplitSimulation split;
    split.reset(initial);
    check_by_id(split, whole.particles, 0);
    for (int step = 1; step <= 3; ++step) {
        whole.step(1.0f / 240);
        split.step(1.0f / 240);
        CHECK(split.pressure_exchanges() > 0);
        CHECK(split.flux_mismatch() == 0);
        check_by_id(split, whole.particles, step);
    }
}
