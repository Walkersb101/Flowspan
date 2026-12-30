#pragma once

#include <array>
#include <cstdint>
#include <span>

#include "flip/simulation.hpp"
#include "sync/step_exchange.hpp"

namespace flip::split_detail {

struct Marker {
  std::uint64_t id;
  float x, y, z, vx, vy, vz;
  std::array<float, 9> affine{};
};

Marker marker_at(const Particles &p, std::size_t i, std::uint64_t id);
void store(Particles &p, std::size_t i, const Marker &marker);
bool finite_affine(const Marker &marker);

sim::Particles owned_markers(const sim::Particles &global, bool left,
                             std::vector<std::uint64_t> &ids);
struct MarkerMigration {
  sim::Particles particles;
  std::vector<std::uint64_t> ids;
};

std::vector<Marker> nearby_markers(const sim::Particles &owned,
                                   const std::vector<std::uint64_t> &ids,
                                   bool left, float h);
sim::Particles deposition_markers(const sim::Particles &owned,
                                  const std::vector<std::uint64_t> &ids,
                                  std::span<const Marker> ghosts, bool left);
std::array<double, 3> advection_momentum(
    const sim::Particles &owned, const std::vector<std::uint64_t> &particle_ids,
    bool is_left, sim::sync::StepExchange &exchange);
MarkerMigration migrate_markers(const sim::Particles &owned,
                                const std::vector<std::uint64_t> &particle_ids,
                                bool is_left,
                                sim::sync::StepExchange &exchange);

}  // namespace flip::split_detail
