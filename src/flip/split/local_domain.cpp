#include "flip/split.hpp"
#include "halo.hpp"
#include "markers.hpp"
#include "projection.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace flip {

using namespace split_detail;
using sim::sync::StepExchange;

LocalDomain::LocalDomain(bool left)
    : is_left(left), simulation({width, n, n, h, {left ? 0 : seam_x - halo * h, 0, 0}}) {}

void LocalDomain::reset(const Particles &global) {
    simulation.particles = owned_markers(global, is_left, particle_ids);
    simulation.grid.clear();
    step_index = 0;
    last_exchanges = 0;
    last_mismatch = last_max_divergence = last_volume_flux = last_pressure_impulse = 0;
    last_advected_momentum = {};
}

void LocalDomain::step(float dt, Exchange &transport) {
    StepExchange exchange(transport, step_index, is_left);
    sim::sync::agree_timestep(exchange, dt);

    auto &grid = simulation.grid;
    auto &owned = simulation.particles;
    grid.clear();
    {
        const auto nearby = nearby_markers(owned, particle_ids, is_left);
        std::vector<Marker> ghosts;
        exchange.swap(Stage::particles, std::span<const Marker>{nearby}, ghosts);
        simulation.scatter_particles(deposition_markers(owned, particle_ids, ghosts, is_left), false);
    }

    exchange_masks(grid, is_left, exchange);
    grid.prepare_extrapolation();
    grid.enforce_walls();
    exchange_velocity(grid, is_left, exchange);
    grid.extrapolate_from_stencils();
    exchange_velocity(grid, is_left, exchange);
    grid.previous.u.values = grid.velocity.u.values;
    grid.previous.v.values = grid.velocity.v.values;
    grid.previous.w.values = grid.velocity.w.values;
    simulation.apply_gravity(dt);
    // Extrapolation never targets an outer wall. As in the unsplit solve,
    // zero wall faces again before forming the pressure source.
    grid.enforce_walls();
    exchange_velocity(grid, is_left, exchange);

    LocalProjection projection(grid, is_left);
    const auto projected = projection.solve(dt, exchange);
    const double mismatch = exchange_velocity(grid, is_left, exchange);
    const double divergence = projection.max_divergence();
    grid.extrapolate_from_stencils();
    exchange_velocity(grid, is_left, exchange);

    // Delay publishing migrated particles and diagnostics until both peers
    // complete the step. A retry rebuilds the entire working grid.
    auto previous = owned;
    try {
        simulation.transfer_grid_to_particles(simulation.flip_ratio);
        simulation.advect_particles(dt);
        const auto momentum = advection_momentum(owned, particle_ids, is_left, exchange);
        simulation.collide_with_box();
        auto [next, next_ids] = migrate_markers(owned, particle_ids, is_left, exchange);

        const auto [peer_div, peer_mismatch, peer_flux, peer_impulse, peer_x, peer_y, peer_z] =
            exchange.swap(Stage::diagnostics,
                          std::array{divergence, mismatch, projected.volume, projected.impulse,
                                     momentum[0], momentum[1], momentum[2]});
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
        last_advected_momentum = {momentum[0] + peer_x, momentum[1] + peer_y, momentum[2] + peer_z};
        ++step_index;
    } catch (...) {
        owned = std::move(previous);
        throw;
    }
}

} // namespace flip
