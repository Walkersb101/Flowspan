#include "flip/split.hpp"

#include <omp.h>

#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "flip/simulation.hpp"

namespace {

void append(sim::Particles &particles, float x, float y, float z, float vx,
            float vy = 0, float vz = 0) {
  const auto i = particles.size();
  particles.resize(i + 1);
  particles.x[i] = x;
  particles.y[i] = y;
  particles.z[i] = z;
  particles.vx[i] = vx;
  particles.vy[i] = vy;
  particles.vz[i] = vz;
}

// The distinct z coordinates identify particles after the two arrays are
// repartitioned.
const sim::Particles *side_containing(const flip::SplitSimulation &split,
                                      float z, std::size_t &index) {
  for (const auto *side : {&split.left(), &split.right()})
    for (std::size_t i = 0; i < side->size(); ++i)
      if (std::abs(side->z[i] - z) < 0.1f) {
        index = i;
        return side;
      }
  return nullptr;
}

void check_same_particles(const flip::SplitSimulation &a,
                          const flip::SplitSimulation &b) {
  for (const auto *side_a : {&a.left(), &a.right()}) {
    const auto &side_b = side_a == &a.left() ? b.left() : b.right();
    REQUIRE(side_a->x == side_b.x);
    REQUIRE(side_a->y == side_b.y);
    REQUIRE(side_a->z == side_b.z);
    REQUIRE(side_a->vx == side_b.vx);
    REQUIRE(side_a->vy == side_b.vy);
    REQUIRE(side_a->vz == side_b.vz);
  }
}

struct RestoreThreads {
  int count = omp_get_max_threads();
  int dynamic = omp_get_dynamic();
  ~RestoreThreads() {
    omp_set_num_threads(count);
    omp_set_dynamic(dynamic);
  }
};

}  // namespace

TEST_CASE(
    "Split reset partitions the unit cube and puts the seam tie on the right",
    "[split]") {
  sim::Particles particles;
  append(particles, 0.25f, 0.3f, 0.2f, 1);
  append(particles, 0.5f, 0.4f, 0.4f, 2);
  append(particles, 0.75f, 0.5f, 0.6f, 3);
  flip::SplitSimulation split;
  split.reset(particles);

  REQUIRE(split.left().size() == 1);
  REQUIRE(split.right().size() == 2);
  CHECK(split.left().x[0] == 0.25f);
  CHECK(split.right().x[0] == 0.5f);
  CHECK(split.right().vx[0] == 2);
  CHECK(split.right().z[1] == 0.6f);
  CHECK(split.flux_mismatch() == 0);
  CHECK(split.max_divergence() == 0);
  CHECK(split.volume_flux() == 0);
  CHECK(split.pressure_impulse() == 0);
}

TEST_CASE("Particles cross the seam both ways with their state intact",
          "[split]") {
  sim::Particles particles;
  append(particles, 0.49f, 0.30f, 0.20f, 8);
  append(particles, 0.51f, 0.70f, 0.80f, -8);
  flip::SplitSimulation split;
  split.reset(particles);

  constexpr float dt = 0.02f;
  split.step(dt);
  REQUIRE(split.left().size() == 1);
  REQUIRE(split.right().size() == 1);
  CHECK(std::abs(split.left().z[0] - 0.80f) < 0.1f);
  CHECK(std::abs(split.right().z[0] - 0.20f) < 0.1f);
  CHECK(split.left().x[0] < 0.5f);
  CHECK(split.right().x[0] >= 0.5f);
  CHECK(split.left().vx[0] < 0);
  CHECK(split.right().vx[0] > 0);
  CHECK(std::isfinite(split.volume_flux()));
  CHECK(std::isfinite(split.pressure_impulse()));
  CHECK(split.flux_mismatch() < 1e-3);
  CHECK(split.max_divergence() < 1e-2);

  // The unsplit solver supplies an independent reference for every carried
  // field.
  flip::Simulation reference;
  reference.particles = particles;
  reference.step(dt);
  for (std::size_t source = 0; source < particles.size(); ++source) {
    std::size_t i = 0;
    const auto *migrated = side_containing(split, particles.z[source], i);
    REQUIRE(migrated != nullptr);
    CHECK(std::abs(migrated->x[i] - reference.particles.x[source]) < 1e-5f);
    CHECK(std::abs(migrated->y[i] - reference.particles.y[source]) < 1e-5f);
    CHECK(std::abs(migrated->z[i] - reference.particles.z[source]) < 1e-5f);
    CHECK(std::abs(migrated->vx[i] - reference.particles.vx[source]) < 1e-4f);
    CHECK(std::abs(migrated->vy[i] - reference.particles.vy[source]) < 1e-4f);
    CHECK(std::abs(migrated->vz[i] - reference.particles.vz[source]) < 1e-4f);
  }
}

TEST_CASE("Split stepping is consistent across thread counts",
          "[split][threading]") {
  RestoreThreads restore;
  omp_set_dynamic(0);
  // Enough particles on both sides to exercise parallel deposition.
  flip::Scenario block;
  block.origin = {0.25f, 0.25f, 0.25f};
  block.samples = {16, 16, 16};
  flip::Simulation seed;
  seed.reset(block);
  const auto &particles = seed.particles;
  flip::SplitSimulation serial, parallel;
  serial.reset(particles);
  parallel.reset(particles);

  omp_set_num_threads(1);
  for (int step = 0; step < 2; ++step) serial.step(1.0f / 120);
  omp_set_num_threads(4);
  for (int step = 0; step < 2; ++step) parallel.step(1.0f / 120);

  check_same_particles(serial, parallel);
  CHECK(std::abs(serial.flux_mismatch() - parallel.flux_mismatch()) < 1e-6);
  CHECK(std::abs(serial.max_divergence() - parallel.max_divergence()) < 1e-6);
  CHECK(std::abs(serial.volume_flux() - parallel.volume_flux()) < 1e-6);
  CHECK(std::abs(serial.pressure_impulse() - parallel.pressure_impulse()) <
        1e-6);
}

TEST_CASE("Split stepping rejects nonpositive and nonfinite time steps",
          "[split]") {
  flip::SplitSimulation split;
  sim::Particles particles;
  split.reset(particles);
  REQUIRE_THROWS_AS(split.step(0), std::invalid_argument);
  REQUIRE_THROWS_AS(split.step(-0.01f), std::invalid_argument);
  REQUIRE_THROWS_AS(split.step(std::numeric_limits<float>::quiet_NaN()),
                    std::invalid_argument);
  REQUIRE_THROWS_AS(split.step(std::numeric_limits<float>::infinity()),
                    std::invalid_argument);
}

TEST_CASE(
    "Split simulation matches unsplit reference at non-default resolutions",
    "[split]") {
  REQUIRE_THROWS_AS(flip::LocalDomain(true, 6), std::invalid_argument);
  REQUIRE_THROWS_AS(flip::LocalDomain(false, 15), std::invalid_argument);
  REQUIRE_THROWS_AS(flip::SplitSimulation(6), std::invalid_argument);
  REQUIRE_THROWS_AS(flip::SplitSimulation(17), std::invalid_argument);

  for (int resolution : {16, 24}) {
    CAPTURE(resolution);
    sim::Particles particles;
    append(particles, 0.49f, 0.30f, 0.20f, 8);
    append(particles, 0.51f, 0.70f, 0.80f, -8);

    flip::SplitSimulation split(resolution);
    REQUIRE(split.domain(true).resolution() == resolution);
    REQUIRE(split.domain(false).resolution() == resolution);
    split.reset(particles);

    flip::Simulation reference(resolution);
    reference.particles = particles;

    constexpr float dt = 0.02f;
    split.step(dt);
    reference.step(dt);

    REQUIRE(split.left().size() == 1);
    REQUIRE(split.right().size() == 1);
    CHECK(split.flux_mismatch() < 1e-3);
    CHECK(split.max_divergence() < 1e-2);
    for (std::size_t source = 0; source < particles.size(); ++source) {
      std::size_t i = 0;
      const auto *migrated = side_containing(split, particles.z[source], i);
      REQUIRE(migrated != nullptr);
      CHECK(std::abs(migrated->x[i] - reference.particles.x[source]) < 1e-5f);
      CHECK(std::abs(migrated->y[i] - reference.particles.y[source]) < 1e-5f);
      CHECK(std::abs(migrated->z[i] - reference.particles.z[source]) < 1e-5f);
      CHECK(std::abs(migrated->vx[i] - reference.particles.vx[source]) < 1e-4f);
      CHECK(std::abs(migrated->vy[i] - reference.particles.vy[source]) < 1e-4f);
      CHECK(std::abs(migrated->vz[i] - reference.particles.vz[source]) < 1e-4f);
    }
  }
}
