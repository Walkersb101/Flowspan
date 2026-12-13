#include "../../apps/wave_metrics.hpp"

#include <catch2/catch_test_macros.hpp>
#include <limits>
#include <sstream>

TEST_CASE("Wave measurements reject invalid samples and wrong owners", "[wave]") {
    sim::Particles p;
    p.resize(2);
    p.x = {0.1f, 0.25f};
    p.y = {0.125f, 0.25f};
    p.vx[0] = std::numeric_limits<float>::infinity();
    flip::wave::Measurement samples;
    samples.add(p);
    CHECK_FALSE(samples.valid);
    CHECK(samples.max_speed == 0);
    CHECK(samples.volume() > 0);
    p.vx[0] = 0;
    flip::wave::Measurement wrong_owner;
    wrong_owner.add(p, 1);
    CHECK_FALSE(wrong_owner.valid);
}

TEST_CASE("Wave comparison records the first difference and largest deviations by ID", "[wave]") {
    sim::Particles reference;
    reference.resize(2);
    reference.x = {0.75f, 0.25f};
    flip::SplitSimulation split;
    split.reset(reference);
    flip::wave::PartitionError error;
    REQUIRE(error.compare(split, reference, 0));
    std::ostringstream report;
    error.report_first_difference(report);
    CHECK(report.str().empty());
    reference.z[1] = 0.125f;
    REQUIRE(error.compare(split, reference, 1));
    reference.vy[0] = -0.5f;
    REQUIRE(error.compare(split, reference, 2));
    error.report_first_difference(report);
    CHECK(report.str() == "  first particle difference at step 1\n");
    CHECK(error.position == 0.125);
    CHECK(error.velocity == 0.5);
    reference.resize(1);
    CHECK_FALSE(error.compare(split, reference, 3));
}
