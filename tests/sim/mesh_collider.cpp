#include "sim/mesh_collider.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <filesystem>
#include <stdexcept>

TEST_CASE("load_mesh_obj round-trips write_mesh_obj and builds accurate SDF",
          "[sim]") {
  // Build a unit box [0.0, 0.5] x [0.0, 0.5] x [0.0, 0.5] with outward normals.
  sim::SurfaceMesh box;
  box.vertices = {
      {0.0f, 0.0f, 0.0f}, {0.5f, 0.0f, 0.0f}, {0.5f, 0.5f, 0.0f},
      {0.0f, 0.5f, 0.0f}, {0.0f, 0.0f, 0.5f}, {0.5f, 0.0f, 0.5f},
      {0.5f, 0.5f, 0.5f}, {0.0f, 0.5f, 0.5f},
  };
  box.triangles = {
      {0, 2, 1}, {0, 3, 2},  // -Z
      {4, 5, 6}, {4, 6, 7},  // +Z
      {0, 1, 5}, {0, 5, 4},  // -Y
      {3, 7, 6}, {3, 6, 2},  // +Y
      {0, 4, 7}, {0, 7, 3},  // -X
      {1, 2, 6}, {1, 6, 5},  // +X
  };

  const auto tmp =
      std::filesystem::temp_directory_path() / "flowspan_collider_test.obj";
  sim::write_mesh_obj(tmp, box);
  const auto loaded = sim::load_mesh_obj(tmp);
  std::filesystem::remove(tmp);

  REQUIRE(loaded.vertices.size() == 8);
  REQUIRE(loaded.triangles.size() == 12);

  const sim::Lattice3D lat(12, 12, 12, 0.1f, {-0.1f, -0.1f, -0.1f});
  sim::MeshCollider collider(loaded, lat);

  CHECK(collider.is_inside({0.25f, 0.25f, 0.25f}));
  CHECK_FALSE(collider.is_inside({0.80f, 0.25f, 0.25f}));
  CHECK(collider.signed_distance({0.75f, 0.25f, 0.25f}) ==
        Catch::Approx(0.25f).margin(0.03f));

  // Particle penetrating the +Y face is pushed out and bounces upward.
  float x = 0.25f, y = 0.45f, z = 0.25f;
  float vx = 0.0f, vy = -2.0f, vz = 0.0f;
  CHECK(collider.collide_particle(x, y, z, vx, vy, vz, 0.5f, 0.0f));
  CHECK(y >= 0.49f);
  CHECK(vy > 0.5f);
}
