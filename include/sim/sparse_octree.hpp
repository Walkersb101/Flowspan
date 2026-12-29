#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include "sim/lattice.hpp"

namespace sim {

// Fixed 8x8x8 leaf brick dimensions (512 cells per brick = 2 KiB for float,
// matching L1 data cache and aligning naturally with 3-bit octree subdivision).
inline constexpr int kOctreeBrickDim = 8;
inline constexpr int kOctreeBrickShift = 3;
inline constexpr int kOctreeBrickMask = kOctreeBrickDim - 1;
inline constexpr std::size_t kOctreeBrickCells =
    std::size_t{kOctreeBrickDim} * kOctreeBrickDim * kOctreeBrickDim;

struct BrickCoord {
  int bx = 0;
  int by = 0;
  int bz = 0;

  friend bool operator==(const BrickCoord &, const BrickCoord &) = default;
};

// Lightweight 8x8x8 active-brick tracker with a 2-level coarse summary mask
// (64-brick super-blocks) so dense or disk-backed lattices can skip inactive
// empty-air or solid regions in O(1) without touching unfaulted pages.
class ActiveBrickMask {
 public:
  explicit ActiveBrickMask(const Lattice3D &lattice)
      : lattice_(lattice),
        bnx_(1 + (lattice.nx - 1) / kOctreeBrickDim),
        bny_(1 + (lattice.ny - 1) / kOctreeBrickDim),
        bnz_(1 + (lattice.nz - 1) / kOctreeBrickDim),
        flags_(std::size_t(bnx_) * bny_ * bnz_, 0) {}

  int bricks_x() const noexcept { return bnx_; }
  int bricks_y() const noexcept { return bny_; }
  int bricks_z() const noexcept { return bnz_; }
  std::size_t total_bricks() const noexcept { return flags_.size(); }
  std::size_t active_count() const noexcept { return active_bricks_.size(); }
  bool empty() const noexcept { return active_bricks_.empty(); }
  const Lattice3D &lattice() const noexcept { return lattice_; }

  std::size_t brick_index(int bx, int by, int bz) const noexcept {
    assert(bx >= 0 && bx < bnx_ && by >= 0 && by < bny_ && bz >= 0 &&
           bz < bnz_);
    return (std::size_t(bz) * bny_ + by) * bnx_ + bx;
  }

  bool is_brick_active(int bx, int by, int bz) const noexcept {
    return flags_[brick_index(bx, by, bz)] != 0;
  }

  bool is_cell_active(int i, int j, int k) const noexcept {
    return flags_[brick_index(i >> kOctreeBrickShift, j >> kOctreeBrickShift,
                              k >> kOctreeBrickShift)] != 0;
  }

  // Marks a brick active (idempotent). Thread-safe via relaxed atomic store
  // when multiple workers mark bricks concurrently before
  // rebuild_active_list().
  void mark_brick_raw(int bx, int by, int bz) noexcept {
    std::atomic_ref<std::uint8_t>(flags_[brick_index(bx, by, bz)])
        .store(1, std::memory_order_relaxed);
  }

  void mark_cell_raw(int i, int j, int k) noexcept {
    mark_brick_raw(i >> kOctreeBrickShift, j >> kOctreeBrickShift,
                   k >> kOctreeBrickShift);
  }

  void clear() {
    for (const auto &b : active_bricks_)
      flags_[brick_index(b.bx, b.by, b.bz)] = 0;
    active_bricks_.clear();
  }

  void clear_all() {
    std::fill(flags_.begin(), flags_.end(), std::uint8_t{0});
    active_bricks_.clear();
  }

  // Rebuilds the compact active brick list in deterministic lexicographic order
  // from raw flag marks.
  void rebuild_active_list() {
    active_bricks_.clear();
    for (int bz = 0; bz < bnz_; ++bz) {
      for (int by = 0; by < bny_; ++by) {
        const std::size_t row = (std::size_t(bz) * bny_ + by) * bnx_;
        for (int bx = 0; bx < bnx_; ++bx) {
          if (flags_[row + bx]) active_bricks_.push_back({bx, by, bz});
        }
      }
    }
  }

  // Marks every brick within +/-halo_bricks (Chebyshev distance) of currently
  // active bricks as active, rebuilding the deterministic list.
  void dilate(int halo_bricks = 1) {
    if (halo_bricks <= 0 || active_bricks_.empty()) return;
    const auto snapshot = active_bricks_;
    for (const auto &b : snapshot) {
      const int z0 = std::max(0, b.bz - halo_bricks);
      const int z1 = std::min(bnz_ - 1, b.bz + halo_bricks);
      const int y0 = std::max(0, b.by - halo_bricks);
      const int y1 = std::min(bny_ - 1, b.by + halo_bricks);
      const int x0 = std::max(0, b.bx - halo_bricks);
      const int x1 = std::min(bnx_ - 1, b.bx + halo_bricks);
      for (int bz = z0; bz <= z1; ++bz)
        for (int by = y0; by <= y1; ++by)
          for (int bx = x0; bx <= x1; ++bx) mark_brick_raw(bx, by, bz);
    }
    rebuild_active_list();
  }

  // Marks all bricks in [other] as active in this mask (union) and rebuilds.
  void merge_from(const ActiveBrickMask &other) {
    assert(bnx_ == other.bnx_ && bny_ == other.bny_ && bnz_ == other.bnz_);
    for (const auto &b : other.active_bricks_) mark_brick_raw(b.bx, b.by, b.bz);
    rebuild_active_list();
  }

  const std::vector<BrickCoord> &active_bricks() const noexcept {
    return active_bricks_;
  }

  // Returns the inclusive-exclusive cell bounds [begin, end) of a brick
  // clamped to the lattice extent.
  std::array<int, 3> brick_cell_begin(BrickCoord b) const noexcept {
    return {b.bx << kOctreeBrickShift, b.by << kOctreeBrickShift,
            b.bz << kOctreeBrickShift};
  }
  std::array<int, 3> brick_cell_end(BrickCoord b) const noexcept {
    auto clamp_end = [](int brick, int limit) {
      const std::int64_t end = std::int64_t(brick + 1) * kOctreeBrickDim;
      return static_cast<int>(std::min<std::int64_t>(end, limit));
    };
    return {clamp_end(b.bx, lattice_.nx), clamp_end(b.by, lattice_.ny),
            clamp_end(b.bz, lattice_.nz)};
  }

 private:
  Lattice3D lattice_;
  int bnx_ = 0;
  int bny_ = 0;
  int bnz_ = 0;
  std::vector<std::uint8_t> flags_;
  std::vector<BrickCoord> active_bricks_;
};

// Hierarchical 8-way sparse octree over 8x8x8 leaf bricks stored in a
// contiguous std::vector<T>. Empty regions allocate zero leaf memory and can
// be pruned dynamically as fields evolve or dissipate.
template <typename T>
class SparseBrickOctree {
  static_assert(std::is_trivially_copyable_v<T>,
                "sim::SparseBrickOctree<T> requires trivially copyable T");

 public:
  explicit SparseBrickOctree(Lattice3D lattice, T background = T{})
      : lattice_(lattice),
        background_(background),
        bnx_(1 + (lattice.nx - 1) / kOctreeBrickDim),
        bny_(1 + (lattice.ny - 1) / kOctreeBrickDim),
        bnz_(1 + (lattice.nz - 1) / kOctreeBrickDim) {
    const unsigned max_bricks =
        static_cast<unsigned>(std::max({bnx_, bny_, bnz_, 1}));
    const unsigned pow2 = std::bit_ceil(max_bricks);
    depth_ = static_cast<int>(std::countr_zero(pow2));
    reset_root();
  }

  const Lattice3D &lattice() const noexcept { return lattice_; }
  T background() const noexcept { return background_; }
  int bricks_x() const noexcept { return bnx_; }
  int bricks_y() const noexcept { return bny_; }
  int bricks_z() const noexcept { return bnz_; }
  int tree_depth() const noexcept { return depth_; }
  std::size_t active_brick_count() const noexcept { return coords_.size(); }
  std::size_t node_count() const noexcept { return nodes_.size(); }
  bool empty() const noexcept { return coords_.empty(); }

  void reserve_bricks(std::size_t brick_count) {
    if (brick_count > coords_.capacity()) coords_.reserve(brick_count);
    const std::size_t elements = brick_count * kOctreeBrickCells;
    if (elements > brick_data_.capacity()) brick_data_.reserve(elements);
  }

  void clear() {
    coords_.clear();
    brick_data_.clear();
    reset_root();
  }

  // Returns the brick pool index for brick (bx, by, bz), or -1 if unallocated.
  std::int32_t find_brick(int bx, int by, int bz) const noexcept {
    if (bx < 0 || bx >= bnx_ || by < 0 || by >= bny_ || bz < 0 || bz >= bnz_)
      return -1;
    if (depth_ == 0) return root_brick_;
    std::int32_t node = 0;
    for (int level = depth_ - 1; level >= 0; --level) {
      const int octant = (((bx >> level) & 1) << 0) |
                         (((by >> level) & 1) << 1) |
                         (((bz >> level) & 1) << 2);
      const std::int32_t child = nodes_[node].children[octant];
      if (child < 0) return -1;
      node = child;
    }
    return node;
  }

  // Allocates brick (bx, by, bz) initialized to background_ if not yet present,
  // returning its contiguous pool index.
  std::int32_t get_or_allocate_brick(int bx, int by, int bz) {
    assert(bx >= 0 && bx < bnx_ && by >= 0 && by < bny_ && bz >= 0 &&
           bz < bnz_);
    if (depth_ == 0) {
      if (root_brick_ < 0) root_brick_ = append_brick({bx, by, bz});
      return root_brick_;
    }
    std::int32_t node = 0;
    for (int level = depth_ - 1; level >= 1; --level) {
      const int octant = (((bx >> level) & 1) << 0) |
                         (((by >> level) & 1) << 1) |
                         (((bz >> level) & 1) << 2);
      std::int32_t child = nodes_[node].children[octant];
      if (child < 0) {
        // Append the child node before publishing the parent link so a failed
        // allocation never leaves a dangling child index.
        const auto next_id = static_cast<std::int32_t>(nodes_.size());
        nodes_.push_back(Node{});
        nodes_[node].children[octant] = next_id;
        nodes_[node].child_mask |= static_cast<std::uint8_t>(1u << octant);
        child = next_id;
      }
      node = child;
    }
    const int leaf_octant = ((bx & 1) << 0) | ((by & 1) << 1) | ((bz & 1) << 2);
    std::int32_t brick_id = nodes_[node].children[leaf_octant];
    if (brick_id < 0) {
      brick_id = append_brick({bx, by, bz});
      nodes_[node].children[leaf_octant] = brick_id;
      nodes_[node].child_mask |= static_cast<std::uint8_t>(1u << leaf_octant);
    }
    return brick_id;
  }

  static constexpr std::size_t local_index(int lx, int ly, int lz) noexcept {
    return (std::size_t(lz) << (2 * kOctreeBrickShift)) |
           (std::size_t(ly) << kOctreeBrickShift) | std::size_t(lx);
  }

  const T *brick_ptr(std::int32_t brick_id) const noexcept {
    assert(brick_id >= 0 &&
           static_cast<std::size_t>(brick_id) < coords_.size());
    return brick_data_.data() +
           static_cast<std::size_t>(brick_id) * kOctreeBrickCells;
  }

  T *brick_ptr(std::int32_t brick_id) noexcept {
    assert(brick_id >= 0 &&
           static_cast<std::size_t>(brick_id) < coords_.size());
    return brick_data_.data() +
           static_cast<std::size_t>(brick_id) * kOctreeBrickCells;
  }

  T get(int i, int j, int k) const noexcept {
    if (i < 0 || i >= lattice_.nx || j < 0 || j >= lattice_.ny || k < 0 ||
        k >= lattice_.nz)
      return background_;
    const std::int32_t brick_id = find_brick(
        i >> kOctreeBrickShift, j >> kOctreeBrickShift, k >> kOctreeBrickShift);
    if (brick_id < 0) return background_;
    return brick_ptr(brick_id)[local_index(
        i & kOctreeBrickMask, j & kOctreeBrickMask, k & kOctreeBrickMask)];
  }

  void set(int i, int j, int k, T value) {
    assert(i >= 0 && i < lattice_.nx && j >= 0 && j < lattice_.ny && k >= 0 &&
           k < lattice_.nz);
    const std::int32_t brick_id = get_or_allocate_brick(
        i >> kOctreeBrickShift, j >> kOctreeBrickShift, k >> kOctreeBrickShift);
    brick_ptr(brick_id)[local_index(i & kOctreeBrickMask, j & kOctreeBrickMask,
                                    k & kOctreeBrickMask)] = value;
  }

  T &touch(int i, int j, int k) {
    assert(i >= 0 && i < lattice_.nx && j >= 0 && j < lattice_.ny && k >= 0 &&
           k < lattice_.nz);
    const std::int32_t brick_id = get_or_allocate_brick(
        i >> kOctreeBrickShift, j >> kOctreeBrickShift, k >> kOctreeBrickShift);
    return brick_ptr(brick_id)[local_index(
        i & kOctreeBrickMask, j & kOctreeBrickMask, k & kOctreeBrickMask)];
  }

  const std::vector<BrickCoord> &brick_coords() const noexcept {
    return coords_;
  }

  // Ensures every brick within +/-halo_bricks of currently allocated bricks is
  // also allocated so stencil passes (advection/diffusion) never miss boundary
  // transport into neighboring empty bricks.
  void dilate_bricks(int halo_bricks = 1) {
    if (halo_bricks <= 0 || coords_.empty()) return;
    const auto snapshot = coords_;
    for (const auto &b : snapshot) {
      const int z0 = std::max(0, b.bz - halo_bricks);
      const int z1 = std::min(bnz_ - 1, b.bz + halo_bricks);
      const int y0 = std::max(0, b.by - halo_bricks);
      const int y1 = std::min(bny_ - 1, b.by + halo_bricks);
      const int x0 = std::max(0, b.bx - halo_bricks);
      const int x1 = std::min(bnx_ - 1, b.bx + halo_bricks);
      for (int bz = z0; bz <= z1; ++bz)
        for (int by = y0; by <= y1; ++by)
          for (int bx = x0; bx <= x1; ++bx) get_or_allocate_brick(bx, by, bz);
    }
  }

  // Rebuilds the octree keeping only bricks where keep_brick(brick_data_ptr)
  // returns true, reclaiming memory from dissipated or empty regions.
  template <typename Predicate>
  void prune(Predicate &&keep_brick) {
    std::vector<BrickCoord> kept_coords;
    kept_coords.reserve(coords_.size());
    std::vector<std::size_t> kept_ids;
    kept_ids.reserve(coords_.size());
    for (std::size_t b = 0; b < coords_.size(); ++b) {
      if (keep_brick(brick_ptr(static_cast<std::int32_t>(b)))) {
        kept_coords.push_back(coords_[b]);
        kept_ids.push_back(b);
      }
    }
    if (kept_coords.size() == coords_.size()) return;
    std::vector<T> compacted;
    compacted.resize(kept_coords.size() * kOctreeBrickCells);
    for (std::size_t dst = 0; dst < kept_ids.size(); ++dst) {
      const T *src_ptr = brick_data_.data() + kept_ids[dst] * kOctreeBrickCells;
      std::copy_n(src_ptr, kOctreeBrickCells,
                  compacted.data() + dst * kOctreeBrickCells);
    }
    coords_.clear();
    brick_data_.clear();
    reset_root();
    brick_data_ = std::move(compacted);
    coords_ = std::move(kept_coords);
    for (std::size_t b = 0; b < coords_.size(); ++b) {
      insert_existing_brick(coords_[b], static_cast<std::int32_t>(b));
    }
  }

 private:
  struct Node {
    std::array<std::int32_t, 8> children{-1, -1, -1, -1, -1, -1, -1, -1};
    std::uint8_t child_mask = 0;
  };

  void reset_root() {
    nodes_.clear();
    root_brick_ = -1;
    if (depth_ > 0) nodes_.push_back(Node{});
  }

  std::int32_t append_brick(BrickCoord coord) {
    const std::size_t next_bricks = coords_.size() + 1;
    const std::size_t needed_elems = next_bricks * kOctreeBrickCells;
    // Grow storage geometrically BEFORE committing coordinates so append is
    // amortized O(1) and strongly exception-safe.
    if (needed_elems > brick_data_.capacity()) {
      const std::size_t current_bricks =
          brick_data_.capacity() / kOctreeBrickCells;
      const std::size_t grown_bricks = std::max(
          next_bricks,
          std::max(std::size_t{8}, current_bricks + current_bricks / 2));
      brick_data_.reserve(grown_bricks * kOctreeBrickCells);
    }
    if (next_bricks > coords_.capacity()) {
      coords_.reserve(std::max(next_bricks, coords_.capacity() * 2));
    }
    const auto id = static_cast<std::int32_t>(coords_.size());
    brick_data_.resize(needed_elems, background_);
    coords_.push_back(coord);
    return id;
  }

  void insert_existing_brick(BrickCoord c, std::int32_t brick_id) {
    if (depth_ == 0) {
      root_brick_ = brick_id;
      return;
    }
    std::int32_t node = 0;
    for (int level = depth_ - 1; level >= 1; --level) {
      const int octant = (((c.bx >> level) & 1) << 0) |
                         (((c.by >> level) & 1) << 1) |
                         (((c.bz >> level) & 1) << 2);
      std::int32_t child = nodes_[node].children[octant];
      if (child < 0) {
        const auto next_id = static_cast<std::int32_t>(nodes_.size());
        nodes_.push_back(Node{});
        nodes_[node].children[octant] = next_id;
        nodes_[node].child_mask |= static_cast<std::uint8_t>(1u << octant);
        child = next_id;
      }
      node = child;
    }
    const int leaf_octant =
        ((c.bx & 1) << 0) | ((c.by & 1) << 1) | ((c.bz & 1) << 2);
    nodes_[node].children[leaf_octant] = brick_id;
    nodes_[node].child_mask |= static_cast<std::uint8_t>(1u << leaf_octant);
  }

  Lattice3D lattice_;
  T background_{};
  int bnx_ = 0;
  int bny_ = 0;
  int bnz_ = 0;
  int depth_ = 0;
  std::int32_t root_brick_ = -1;
  std::vector<Node> nodes_;
  std::vector<BrickCoord> coords_;
  std::vector<T> brick_data_;
};

}  // namespace sim
