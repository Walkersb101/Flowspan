#include "halo.hpp"

#include <algorithm>
#include <cmath>

namespace flip::split_detail {

using sim::sync::Stage;
using sim::sync::StepExchange;

void exchange_masks(MacGrid &grid, bool left, StepExchange &exchange) {
  const int n = grid.cells.ny;
  const int half = n / 2;
  std::vector<std::uint8_t> local, peer;
  local.reserve(std::size_t(halo) * n * n);
  visit_columns(
      left ? half - halo : halo, halo, grid.cells, [&](int i, int j, int k) {
        local.push_back(grid.cell_types[grid.pressure.index(i, j, k)] ==
                        CellType::fluid);
      });
  exchange.swap(Stage::velocity, std::span<const std::uint8_t>{local}, peer,
                local.size());
  std::size_t index = 0;
  visit_columns(left ? half : 0, halo, grid.cells, [&](int i, int j, int k) {
    grid.cell_types[grid.pressure.index(i, j, k)] =
        peer[index++] ? CellType::fluid : CellType::air;
  });

  std::vector<float> local_phi, peer_phi;
  local_phi.reserve(halo * n * n);
  visit_columns(
      left ? half - halo : halo, halo, grid.cells,
      [&](int i, int j, int k) { local_phi.push_back(grid.phi(i, j, k)); });
  exchange.swap(Stage::velocity, std::span<const float>{local_phi}, peer_phi,
                local_phi.size());
  index = 0;
  visit_columns(left ? half : 0, halo, grid.cells, [&](int i, int j, int k) {
    grid.phi(i, j, k) = peer_phi[index++];
  });
}

void exchange_volume_fraction(MacGrid &grid, bool left,
                              StepExchange &exchange) {
  const int n = grid.cells.ny;
  const int half = n / 2;
  std::vector<float> local_f, peer_f;
  local_f.reserve(std::size_t(halo) * n * n);
  visit_columns(left ? half - halo : halo, halo, grid.cells,
                [&](int i, int j, int k) {
                  local_f.push_back(grid.volume_fraction(i, j, k));
                });
  exchange.swap(Stage::velocity, std::span<const float>{local_f}, peer_f,
                local_f.size());
  std::size_t index = 0;
  visit_columns(left ? half : 0, halo, grid.cells, [&](int i, int j, int k) {
    grid.volume_fraction(i, j, k) = peer_f[index++];
  });
}

// The left domain owns the shared u face. Send owner columns, including
// tangential components, for extrapolation and grid-to-particle interpolation.
double exchange_velocity(MacGrid &grid, bool left, StepExchange &exchange) {
  const int n = grid.cells.ny;
  const int half = n / 2;
  const std::size_t seam_size = std::size_t(n) * n;
  double mismatch = 0;
  auto &[u, v, w] = grid.velocity;
  const auto fields = {&u, &v, &w};
  std::vector<float> local, peer;
  local.reserve(std::size_t(halo) * n * (3 * n + 2) + seam_size);
  for (auto *field : fields) {
    const bool normal = field == &u;
    const int first = left ? half - halo : halo + normal;
    visit_columns(
        first, halo + (left && normal), field->lattice,
        [&](int i, int j, int k) { local.push_back((*field)(i, j, k)); });
  }
  const std::size_t expected =
      left ? local.size() - seam_size : local.size() + seam_size;
  exchange.swap(Stage::velocity, std::span<const float>{local}, peer, expected);
  std::size_t index = 0;
  for (auto *field : fields) {
    const bool normal = field == &u;
    const int first = left ? half + normal : 0;
    visit_columns(first, halo + (!left && normal), field->lattice,
                  [&](int i, int j, int k) {
                    if (!left && normal && i == halo) {
                      const auto cell = grid.pressure.index(i, j, k);
                      if (grid.cell_types[cell] == CellType::fluid &&
                          grid.cell_types[cell - 1] == CellType::fluid)
                        mismatch = std::max(
                            mismatch,
                            std::abs(double(u(i, j, k)) - peer[index]));
                    }
                    (*field)(i, j, k) = peer[index++];
                  });
  }
  return mismatch;
}

}  // namespace flip::split_detail
