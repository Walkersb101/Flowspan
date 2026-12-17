#include "sim/sampling.hpp"

#include <array>
#include <catch2/catch_test_macros.hpp>
#include <stdexcept>

#include "sim/lattice.hpp"
#include "sim/source_sink.hpp"

TEST_CASE("Staggered field geometry and sampling work on a non-cubic lattice",
          "[primitives]") {
  const sim::Lattice3D cells{2, 3, 4, 0.5f, {-1, 2, 3}};
  sim::StaggeredFaces faces(cells);
  REQUIRE(faces.u.values.size() == 36);
  REQUIRE(faces.v.values.size() == 32);
  REQUIRE(faces.w.values.size() == 30);
  REQUIRE(faces.u.lattice.position(2, 0, 0, sim::StaggeredFaces::x_offset) ==
          std::array{0.0f, 2.25f, 3.25f});
  REQUIRE(faces.v.lattice.position(0, 3, 0, sim::StaggeredFaces::y_offset) ==
          std::array{-0.75f, 3.5f, 3.25f});
  for (auto [i, j, k] : faces.w.cells()) faces.w(i, j, k) = i + 2 * j + 4 * k;
  const auto [k, z] = sim::clamped_axis(9.0f, faces.w.lattice.nz);
  REQUIRE(k == 3);
  REQUIRE(z == 1);
  REQUIRE(sim::trilinear(faces.w.values.data(), faces.w.index(0, 1, k), 2, 6,
                         0.5f, 0.25f, z) == 19);
}

TEST_CASE("ParticleSource rejects non-positive sample counts", "[primitives]") {
  sim::Particles particles;
  sim::ParticleSource invalid;
  invalid.samples = {4, 0, 4};
  CHECK_THROWS_AS(sim::emit_particles(particles, invalid),
                  std::invalid_argument);
  invalid.samples = {-1, 2, 2};
  CHECK_THROWS_AS(sim::emit_particles(particles, invalid),
                  std::invalid_argument);
  CHECK(particles.size() == 0);
}
