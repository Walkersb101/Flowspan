#include "sim/sparse_octree.hpp"

#include <catch2/catch_test_macros.hpp>

TEST_CASE(
    "ActiveBrickMask tracks, dilates, and clears bricks deterministically",
    "[sim][octree]") {
  const sim::Lattice3D lat(30, 18, 25, 0.1f);
  sim::ActiveBrickMask mask(lat);
  REQUIRE(mask.bricks_x() == 4);
  REQUIRE(mask.bricks_y() == 3);
  REQUIRE(mask.bricks_z() == 4);
  REQUIRE(mask.empty());

  mask.mark_cell_raw(9, 10, 17);  // brick (1, 1, 2)
  mask.rebuild_active_list();
  REQUIRE(mask.active_count() == 1);
  CHECK(mask.is_cell_active(8, 8, 16));
  CHECK(mask.is_cell_active(15, 15, 23));
  CHECK_FALSE(mask.is_cell_active(0, 0, 0));

  mask.dilate(1);
  // 3 x 3 x 3 neighborhood around (1, 1, 2), all in bounds for (4, 3, 4).
  CHECK(mask.active_count() == 27);
  CHECK(mask.is_brick_active(0, 0, 1));
  CHECK(mask.is_brick_active(2, 2, 3));
  CHECK_FALSE(mask.is_brick_active(3, 0, 0));

  mask.clear();
  CHECK(mask.empty());
  CHECK_FALSE(mask.is_brick_active(1, 1, 2));
}

TEST_CASE("SparseBrickOctree allocates on demand, dilates, and prunes",
          "[sim][octree]") {
  const sim::Lattice3D lat(64, 48, 32, 0.05f);
  sim::SparseBrickOctree<float> tree(lat, -1.0f);
  REQUIRE(tree.empty());
  CHECK(tree.get(10, 20, 15) == -1.0f);
  CHECK(tree.get(-1, 0, 0) == -1.0f);

  tree.set(10, 20, 15, 3.5f);
  tree.set(63, 47, 31, 7.25f);
  CHECK(tree.active_brick_count() == 2);
  CHECK(tree.get(10, 20, 15) == 3.5f);
  CHECK(tree.get(11, 20, 15) == -1.0f);
  CHECK(tree.get(63, 47, 31) == 7.25f);

  tree.dilate_bricks(1);
  CHECK(tree.active_brick_count() > 2);
  CHECK(tree.get(10, 20, 15) == 3.5f);

  // Prune all background-only bricks back down to the 2 populated bricks.
  tree.prune([](const float *brick) {
    for (std::size_t i = 0; i < sim::kOctreeBrickCells; ++i) {
      if (brick[i] > 0.0f) return true;
    }
    return false;
  });
  CHECK(tree.active_brick_count() == 2);
  CHECK(tree.get(10, 20, 15) == 3.5f);
  CHECK(tree.get(63, 47, 31) == 7.25f);
  CHECK(tree.get(0, 0, 0) == -1.0f);
}

TEST_CASE("SparseBrickOctree grows geometrically without quadratic copying",
          "[sim][octree]") {
  const sim::Lattice3D lat(128, 128, 128, 0.01f);
  sim::SparseBrickOctree<float> tree(lat, 0.0f);
  for (int bz = 0; bz < 16; ++bz)
    for (int by = 0; by < 16; ++by)
      for (int bx = 0; bx < 16; ++bx) tree.get_or_allocate_brick(bx, by, bz);
  CHECK(tree.active_brick_count() == 4096);
}
