#include "projection.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "../free_surface_projection.hpp"
#include "halo.hpp"

namespace flip::split_detail {

using sim::sync::Stage;
using sim::sync::StepExchange;

static_assert(pressure_batch > 0 &&
              free_surface::residual_interval % pressure_batch == 0);
static_assert(free_surface::max_sweeps % free_surface::residual_interval == 0);
static_assert(color_steps <= half);

LocalProjection::LocalProjection(MacGrid &grid, bool left,
                                 std::vector<float> &scaled_pressure_scratch)
    : grid(grid),
      left_side(left),
      begin(left ? 0 : color_steps),
      end(begin + half),
      seam_cell(left ? end - 1 : begin),
      ghost_cell(left ? end : begin - 1),
      grid_offset(left ? 0 : color_steps - halo),
      scaled_pressure(scaled_pressure_scratch),
      source(pressure_batch == 1 ? grid.divergence.values : wide_source),
      masks(pressure_batch == 1 ? grid.cell_types : wide_masks) {
  const int size = pressure_width * n * n;
  scaled_pressure.assign(size, 0.0f);
  if constexpr (pressure_batch > 1) {
    source.resize(size);
    masks.resize(size, CellType::air);
    // Seam diagnostics also use the mask when projection is skipped.
    visit_columns(ghost_cell, 1, grid.cells, [&](int i, int j, int k) {
      masks[index(i, j, k)] =
          grid.cell_types[grid.pressure.index(i - grid_offset, j, k)];
    });
  }
  for (int k = 0; k < n; ++k)
    for (int j = 0; j < n; ++j)
      for (int i = begin; i < end; ++i) {
        const int cell = index(i, j, k);
        const int grid_i = i - grid_offset;
        if constexpr (pressure_batch > 1)
          masks[cell] = grid.cell_types[grid.pressure.index(grid_i, j, k)];
        if (!wet(cell)) continue;
        active[color(i, j, k)].push_back(make_stencil(i, j, k, cell));
        const float div = free_surface::divergence(grid.velocity, grid_i, j, k);
        source[cell] = div;
        initial_residual = residual_max(initial_residual, div);
      }
}

ProjectionResult LocalProjection::solve(float dt, StepExchange &exchange) {
  using namespace free_surface;
  const int local_count = static_cast<int>(active[0].size() + active[1].size());
  const auto [peer_count, peer_residual] = exchange.swap(
      Stage::convergence, std::array{float(local_count), initial_residual});
  const float initial = std::max(initial_residual, peer_residual);
  if (!std::isfinite(initial))
    throw std::runtime_error("Nonfinite split pressure source");
  const float tolerance =
      std::max(absolute_tolerance, relative_tolerance * initial);
  const auto correction =
      correction_factors(local_count + static_cast<int>(peer_count));
  ProjectionResult result;
  if (initial > tolerance) {
    // As in the unsplit projection, use the last iterate at the
    // sweep cap. Both domains use the same global stopping decision.
    result.exchanges += prepare_pressure_halo(exchange);
    // Both colors start at zero on both peers for the first batch.

    const auto relax = [&](const std::vector<Stencil> &cells) {
      for (const auto &stencil : cells)
        scaled_pressure[stencil.cell] +=
            correction[stencil.diagonal] * error(stencil);
    };
    for (int sweep = pressure_batch; sweep <= max_sweeps;
         sweep += pressure_batch) {
      for (int step = 0; step < color_steps; ++step) {
        const int parity = step % 2;
        relax(active[parity]);
        // Each color step consumes one column of valid old values.
        // Same-color cells are independent across the seam.
        for (int depth = 0; depth < color_steps - step - 1; ++depth)
          relax(ghost_active[depth][parity]);
      }
      // Refresh the seam for residuals and velocity correction, and
      // supply the old centers and neighbors for the next batch.
      exchange_samples(scaled_pressure, owned_pressure, ghost_pressure,
                       exchange);
      ++result.exchanges;
      if (sweep % residual_interval == 0) {
        float residual = 0;
        for (const auto &color : active)
          for (const auto &stencil : color)
            residual = residual_max(residual, error(stencil));
        const float peer =
            exchange.swap(Stage::convergence, std::array{residual})[0];
        const float maximum = std::max(residual, peer);
        if (!std::isfinite(maximum))
          throw std::runtime_error("Nonfinite split pressure residual");
        if (maximum <= tolerance) break;
      }
    }
    apply_velocity_correction();
  }

  if (left_side) {
    for (int k = 0; k < n; ++k)
      for (int j = 0; j < n; ++j) {
        const int local = index(seam_cell, j, k);
        const int remote = index(ghost_cell, j, k);
        if (wet(local) || wet(remote))
          result.volume +=
              grid.velocity.u(end - grid_offset, j, k) * double(dt) * h * h;
        // Average center pressures on wet/wet faces. The right
        // domain receives the positive x impulse at unit density.
        if (wet(local) && wet(remote))
          result.impulse +=
              0.5 * (double(scaled_pressure[local]) + scaled_pressure[remote]) *
              h * h * h * h;
      }
  }
  return result;
}

double LocalProjection::max_divergence() const {
  float maximum = 0;
  for (const auto &color : active)
    for (const auto &stencil : color) {
      const int cell = stencil.cell;
      const int i = cell % pressure_width - grid_offset;
      const int j = cell / pressure_width % n, k = cell / (pressure_width * n);
      const float div = free_surface::divergence(grid.velocity, i, j, k);
      maximum = residual_max(maximum, div);
    }
  return maximum;
}

float LocalProjection::residual_max(float maximum, float value) {
  return std::isfinite(value) ? std::max(maximum, std::abs(value))
                              : std::numeric_limits<float>::infinity();
}

int LocalProjection::index(int i, int j, int k) {
  return (k * n + j) * pressure_width + i;
}

bool LocalProjection::wet(int cell) const {
  return masks[cell] == CellType::fluid;
}

float LocalProjection::error(const Stencil &stencil) const {
  return free_surface::pressure_error(scaled_pressure, stencil.cell,
                                      stencil.neighbors, source[stencil.cell]);
}

int LocalProjection::color(int i, int j, int k) const {
  const int global_i = i + (left_side ? 0 : half - color_steps);
  return (global_i + j + k) % 2;
}

LocalProjection::Stencil LocalProjection::make_stencil(int i, int j, int k,
                                                       int cell) const {
  // The outermost ghost column supplies values but is never relaxed.
  // With a full half-tank halo it lies at the opposite physical wall.
  const int global_i = i + (left_side ? 0 : half - color_steps);
  const bool has_left = global_i > 0;
  const bool has_right = global_i < n - 1;
  assert(!has_left || i > 0);
  assert(!has_right || i < pressure_width - 1);
  return {
      cell,
      has_left + has_right + (j > 0) + (j < n - 1) + (k > 0) + (k < n - 1),
      {has_left ? cell - 1 : cell, has_right ? cell + 1 : cell,
       j > 0 ? cell - pressure_width : cell,
       j < n - 1 ? cell + pressure_width : cell,
       k > 0 ? cell - pressure_width * n : cell,
       k < n - 1 ? cell + pressure_width * n : cell},
  };
}

int LocalProjection::prepare_pressure_halo(StepExchange &exchange) {
  const int outward = ghost_cell - seam_cell;
  // Both peers enumerate matching columns from the seam outward.
  if constexpr (pressure_batch > 1) {
    std::vector<std::uint8_t> local, peer;
    local.reserve(color_steps * n * n);
    for (int depth = 0; depth < color_steps; ++depth)
      visit_columns(
          seam_cell - outward * depth, 1, grid.cells,
          [&](int i, int j, int k) { local.push_back(wet(index(i, j, k))); });
    exchange.swap(Stage::pressure, std::span<const std::uint8_t>{local}, peer,
                  local.size());
    std::size_t sample = 0;
    for (int depth = 0; depth < color_steps; ++depth)
      visit_columns(ghost_cell + outward * depth, 1, grid.cells,
                    [&](int i, int j, int k) {
                      masks[index(i, j, k)] =
                          peer[sample++] ? CellType::fluid : CellType::air;
                    });
  }

  std::vector<int> owned_source, ghost_source;
  for (int depth = 0; depth < color_steps; ++depth) {
    // The seam's last red update is already exact locally. The
    // outermost column supplies only black neighbours for step 0.
    const auto needs_pressure = [depth](int parity) {
      return parity == 1 || (depth > 0 && depth < color_steps - 1);
    };
    // A source is needed only if this cell is relaxed at least once.
    const auto needs_source = [depth](int parity) {
      return depth + parity < color_steps - 1;
    };
    visit_columns(seam_cell - outward * depth, 1, grid.cells,
                  [&](int i, int j, int k) {
                    const int cell = index(i, j, k);
                    if (!wet(cell)) return;
                    const int parity = color(i, j, k);
                    if (needs_pressure(parity)) owned_pressure.push_back(cell);
                    if (needs_source(parity)) owned_source.push_back(cell);
                  });
    visit_columns(
        ghost_cell + outward * depth, 1, grid.cells, [&](int i, int j, int k) {
          const int cell = index(i, j, k);
          if (!wet(cell)) return;
          const int parity = color(i, j, k);
          if (needs_pressure(parity)) ghost_pressure.push_back(cell);
          if (needs_source(parity)) {
            ghost_source.push_back(cell);
            ghost_active[depth][parity].push_back(make_stencil(i, j, k, cell));
          }
        });
  }
  exchange_samples(source, owned_source, ghost_source, exchange);
  return pressure_batch == 1 ? 1 : 2;
}

void LocalProjection::exchange_samples(std::vector<float> &field,
                                       const std::vector<int> &owned,
                                       const std::vector<int> &ghost,
                                       StepExchange &exchange) {
  outgoing.resize(owned.size());
  for (std::size_t i = 0; i < owned.size(); ++i) outgoing[i] = field[owned[i]];
  exchange.swap(Stage::pressure, std::span<const float>{outgoing}, incoming,
                ghost.size());
  for (std::size_t i = 0; i < ghost.size(); ++i) field[ghost[i]] = incoming[i];
}

void LocalProjection::apply_velocity_correction() {
  auto &[u, v, w] = grid.velocity;
  for (const auto &color : active)
    for (const auto &stencil : color) {
      const int cell = stencil.cell;
      const int i = cell % pressure_width - grid_offset;
      const int j = cell / pressure_width % n, k = cell / (pressure_width * n);
      const auto &[left, right, bottom, top, back, front] = stencil.neighbors;
      // The right domain independently predicts the seam velocity
      // for comparison before the left owner's value replaces it.
      if (left != cell)
        u(i, j, k) -= h * (scaled_pressure[cell] - scaled_pressure[left]);
      if (bottom != cell)
        v(i, j, k) -= h * (scaled_pressure[cell] - scaled_pressure[bottom]);
      if (back != cell)
        w(i, j, k) -= h * (scaled_pressure[cell] - scaled_pressure[back]);
      if (right != cell && !wet(right))
        u(i + 1, j, k) -= h * (scaled_pressure[right] - scaled_pressure[cell]);
      if (top != cell && !wet(top))
        v(i, j + 1, k) -= h * (scaled_pressure[top] - scaled_pressure[cell]);
      if (front != cell && !wet(front))
        w(i, j, k + 1) -= h * (scaled_pressure[front] - scaled_pressure[cell]);
    }

  // At a wet right seam cell, its negative face belongs to the left
  // rank. Use exactly the correction that cell would apply in the tank.
  if (left_side)
    for (int k = 0; k < n; ++k)
      for (int j = 0; j < n; ++j) {
        const int remote = index(ghost_cell, j, k);
        if (wet(remote))
          u(end - grid_offset, j, k) -=
              h * (scaled_pressure[remote] - scaled_pressure[remote - 1]);
      }
}

}  // namespace flip::split_detail
