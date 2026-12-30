#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <utility>

#include "../plic_advection.hpp"
#include "../step_stages.hpp"
#include "flip/plic.hpp"
#include "flip/split.hpp"
#include "halo.hpp"
#include "markers.hpp"
#include "projection.hpp"

namespace flip {

using namespace split_detail;
using sim::sync::StepExchange;

LocalDomain::LocalDomain(bool left, int resolution)
    : is_left(left), simulation(local_lattice(left, resolution)) {}

void LocalDomain::initialize_volume_fraction(std::array<float, 3> box_min,
                                             std::array<float, 3> box_max) {
  flip::initialize_volume_fraction(simulation.grid.volume_fraction, box_min,
                                   box_max);
}

void LocalDomain::initialize_volume_fraction(
    const std::function<double(double, double)> &surface_y) {
  flip::initialize_volume_fraction(simulation.grid.volume_fraction, surface_y);
}

double LocalDomain::owned_volume() const {
  const auto &f = simulation.grid.volume_fraction;
  const int n = f.lattice.ny;
  const int half = n / 2;
  const int begin = is_left ? 0 : halo;
  const int end = begin + half;
  double total = 0.0;
  for (int k = 0; k < n; ++k)
    for (int j = 0; j < n; ++j)
      for (int i = begin; i < end; ++i) total += double(f(i, j, k));
  return total;
}

void LocalDomain::reset(const Particles &global) {
  simulation.particles = owned_markers(global, is_left, particle_ids);
  simulation.grid.clear();
  step_index = 0;
  last_exchanges = 0;
  last_mismatch = last_max_divergence = last_volume_flux =
      last_pressure_impulse = 0;
  last_advected_momentum = {};
}

void LocalDomain::step(float dt, Exchange &transport) {
  StepExchange exchange(transport, step_index, is_left);
  sim::sync::agree_timestep(exchange, dt);

  auto &grid = simulation.grid;
  auto &owned = simulation.particles;
  auto saved_vof = grid.volume_fraction.values;
  auto previous = owned;

  // Delay publishing the accepted state until both peers complete the step.
  try {
    const auto local_mode = static_cast<std::uint8_t>(simulation.transfer_mode);
    const auto local_has_vof = static_cast<std::uint8_t>(
        std::ranges::any_of(saved_vof, [](float f) { return f > 0.0f; }));
    const auto [peer_mode, peer_has_vof] = exchange.swap(
        Stage::convergence, std::array{local_mode, local_has_vof});
    if (peer_mode != local_mode)
      throw std::runtime_error("Split peers have different transfer modes");
    const bool use_plic = simulation.transfer_mode == TransferMode::apic &&
                          (local_has_vof || peer_has_vof);

    grid.clear();
    grid.volume_fraction.values = saved_vof;

    {
      const auto nearby =
          nearby_markers(owned, particle_ids, is_left, grid.cells.spacing);
      std::vector<Marker> ghosts;
      exchange.swap(Stage::particles, std::span<const Marker>{nearby}, ghosts);
      simulation.scatter_particles(
          deposition_markers(owned, particle_ids, ghosts, is_left));
    }

    std::vector<PlicPlane> plic_planes;
    if (use_plic) {
      exchange_volume_fraction(grid, is_left, exchange);
      reconstruct_plic(grid.volume_fraction, plic_planes, grid.phi,
                       grid.cell_types);
      fill_unsupported_active_faces(grid, 2);
    }

    exchange_masks(grid, is_left, exchange);
    grid.enforce_walls();
    exchange_velocity(grid, is_left, exchange);
    save_pre_force_velocity(grid);
    simulation.apply_gravity(dt);
    grid.enforce_walls();
    exchange_velocity(grid, is_left, exchange);

    LocalProjection projection(grid, is_left, simulation.transfer_mode,
                               plic_planes);
    const auto projected = projection.solve(dt, exchange);
    const double mismatch = exchange_velocity(grid, is_left, exchange);
    const double divergence = projection.max_divergence();

    if (use_plic) {
      extrapolate_air_velocity(grid, 2);
      exchange_velocity(grid, is_left, exchange);
      const double local_max_cfl =
          plic_detail::max_face_cfl(grid.velocity, dt, grid.cells.spacing);
      const double peer_max_cfl =
          exchange.swap(Stage::velocity, std::array{local_max_cfl})[0];
      const int substeps =
          plic_detail::substep_count(std::max(local_max_cfl, peer_max_cfl));
      const float sub_dt = dt / static_cast<float>(substeps);
      const int half = grid.cells.ny / 2;
      const int x_begin = is_left ? 0 : halo;
      const int x_end = x_begin + half;
      for (int sub = 0; sub < substeps; ++sub) {
        exchange_volume_fraction(grid, is_left, exchange);
        advect_volume_fraction_plic(grid.volume_fraction, grid.velocity, sub_dt,
                                    static_cast<int>(step_index) + sub, x_begin,
                                    x_end, /*forced_substeps=*/1);
      }
    }
    simulation.transfer_grid_to_particles(simulation.flip_ratio);
    simulation.advect_particles(dt);
    const auto momentum =
        advection_momentum(owned, particle_ids, is_left, exchange);
    simulation.collide_with_box({0.0f, 0.0f, 0.0f}, {1.0f, 1.0f, 1.0f});
    auto [next, next_ids] =
        migrate_markers(owned, particle_ids, is_left, exchange);

    const std::array diagnostics_packet{
        divergence,  mismatch,    projected.volume, projected.impulse,
        momentum[0], momentum[1], momentum[2]};
    static_assert(diagnostics_packet.size() <= split_diagnostics_doubles);
    const auto [peer_div, peer_mismatch, peer_flux, peer_impulse, peer_x,
                peer_y, peer_z] =
        exchange.swap(Stage::diagnostics, diagnostics_packet);
    const double maximum = std::max(divergence, peer_div);
    if (!std::isfinite(maximum))
      throw std::runtime_error("Nonfinite result in split timestep");

    owned = std::move(next);
    particle_ids = std::move(next_ids);
    last_exchanges = projected.exchanges;
    last_mismatch = std::max(mismatch, peer_mismatch);
    last_max_divergence = maximum;
    last_volume_flux = projected.volume + peer_flux;
    last_pressure_impulse = projected.impulse + peer_impulse;
    last_advected_momentum = {momentum[0] + peer_x, momentum[1] + peer_y,
                              momentum[2] + peer_z};
    ++step_index;
  } catch (...) {
    owned = std::move(previous);
    grid.volume_fraction.values = std::move(saved_vof);
    throw;
  }
}

}  // namespace flip
