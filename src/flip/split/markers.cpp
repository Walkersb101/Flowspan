#include "markers.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

#include "geometry.hpp"

namespace flip::split_detail {

using sim::sync::Stage;

Marker marker_at(const Particles &p, std::size_t i, std::uint64_t id) {
  Marker marker{id, p.x[i], p.y[i], p.z[i], p.vx[i], p.vy[i], p.vz[i]};
  if (!p.c_ux.empty()) {
    marker.affine = {p.c_ux[i], p.c_uy[i], p.c_uz[i], p.c_vx[i], p.c_vy[i],
                     p.c_vz[i], p.c_wx[i], p.c_wy[i], p.c_wz[i]};
  }
  return marker;
}

void store(Particles &p, std::size_t i, const Marker &m) {
  p.x[i] = m.x;
  p.y[i] = m.y;
  p.z[i] = m.z;
  p.vx[i] = m.vx;
  p.vy[i] = m.vy;
  p.vz[i] = m.vz;
  const std::array affine{&p.c_ux, &p.c_uy, &p.c_uz, &p.c_vx, &p.c_vy,
                          &p.c_vz, &p.c_wx, &p.c_wy, &p.c_wz};
  for (std::size_t c = 0; c < affine.size(); ++c) (*affine[c])[i] = m.affine[c];
}

bool finite_affine(const Marker &m) {
  return std::ranges::all_of(m.affine,
                             [](float c) { return std::isfinite(c); });
}

namespace {

bool valid(const Marker &m) {
  for (float x : {m.x, m.y, m.z})
    if (!(x >= 0 && x <= 1)) return false;
  return std::isfinite(m.vx) && std::isfinite(m.vy) && std::isfinite(m.vz) &&
         finite_affine(m);
}

bool belongs_to_left(const Marker &m) { return m.x < seam_x; }

template <class Predicate>
std::vector<Marker> select(const Particles &p,
                           const std::vector<std::uint64_t> &ids,
                           Predicate keep) {
  std::vector<Marker> selected;
  for (std::size_t i = 0; i < ids.size(); ++i)
    if (keep(p.x[i])) selected.push_back(marker_at(p, i, ids[i]));
  return selected;
}

// Stable IDs establish the unsplit deposition order, including across the join.
Particles merge_markers(const Particles &local,
                        const std::vector<std::uint64_t> &local_ids,
                        std::span<const Marker> remote,
                        std::vector<std::uint64_t> *ids = nullptr) {
  Particles result;
  result.resize(local_ids.size() + remote.size());
  if (ids) ids->resize(result.size());
  std::size_t a = 0, b = 0;
  for (std::size_t i = 0; i < result.size(); ++i) {
    if (a < local_ids.size() && b < remote.size() &&
        local_ids[a] == remote[b].id)
      throw std::runtime_error("Peer sent a locally owned particle ID");
    const bool use_local = b == remote.size() || (a < local_ids.size() &&
                                                  local_ids[a] < remote[b].id);
    const auto m = use_local ? marker_at(local, a, local_ids[a]) : remote[b];
    a += use_local;
    b += !use_local;
    store(result, i, m);
    if (ids) (*ids)[i] = m.id;
  }
  return result;
}

void validate_markers(std::span<const Marker> markers, bool left) {
  for (std::size_t i = 0; i < markers.size(); ++i)
    if (!valid(markers[i]) || belongs_to_left(markers[i]) != left ||
        (i && markers[i - 1].id >= markers[i].id))
      throw std::runtime_error("Invalid particle data from split peer");
}

}  // namespace

Particles owned_markers(const Particles &global, bool left,
                        std::vector<std::uint64_t> &ids) {
  global.validate();
  std::vector<Marker> owned;
  for (std::size_t i = 0; i < global.size(); ++i) {
    const auto m = marker_at(global, i, i);
    if (!valid(m))
      throw std::invalid_argument(
          "Split requires in-domain positions and finite velocity and affine "
          "fields");
    if (belongs_to_left(m) == left) owned.push_back(m);
  }
  return merge_markers({}, {}, owned, &ids);
}

std::vector<Marker> nearby_markers(const Particles &owned,
                                   const std::vector<std::uint64_t> &ids,
                                   bool left, float h) {
  // Two ghost cell columns, plus a margin for the transfer stencil.
  return select(owned, ids, [&](float x) {
    return left ? x >= seam_x - (halo + 1) * h : x < seam_x + (halo + 1) * h;
  });
}

Particles deposition_markers(const Particles &owned,
                             const std::vector<std::uint64_t> &ids,
                             std::span<const Marker> ghosts, bool left) {
  validate_markers(ghosts, !left);
  return merge_markers(owned, ids, ghosts);
}

std::array<double, 3> advection_momentum(
    const Particles &owned, const std::vector<std::uint64_t> &particle_ids,
    bool is_left, sim::sync::StepExchange &exchange) {
  std::array<double, 3> momentum{};
  const double sign = is_left ? 1 : -1;
  bool markers_valid = true;
  for (std::size_t i = 0; i < owned.size(); ++i) {
    const auto m = marker_at(owned, i, particle_ids[i]);
    // Advection can cross the physical walls. Finite coordinates
    // are enough here; the physical collision then clamps them.
    markers_valid &= std::isfinite(m.x) && std::isfinite(m.y) &&
                     std::isfinite(m.z) && std::isfinite(m.vx) &&
                     std::isfinite(m.vy) && std::isfinite(m.vz) &&
                     finite_affine(m);
    if (belongs_to_left(m) == is_left) continue;
    momentum[0] += sign * m.vx;
    momentum[1] += sign * m.vy;
    momentum[2] += sign * m.vz;
  }

  const auto [peer_markers_valid] = exchange.swap(
      Stage::convergence, std::array{std::uint8_t(markers_valid)});
  if (!markers_valid || !peer_markers_valid)
    throw std::runtime_error("Nonfinite particle state after split advection");

  return momentum;
}

MarkerMigration migrate_markers(const Particles &owned,
                                const std::vector<std::uint64_t> &particle_ids,
                                bool is_left,
                                sim::sync::StepExchange &exchange) {
  const auto outgoing = select(
      owned, particle_ids, [&](float x) { return (x < seam_x) != is_left; });
  std::vector<Marker> incoming;
  exchange.swap(Stage::migration, std::span<const Marker>{outgoing}, incoming);
  validate_markers(incoming, is_left);
  Particles retained;
  retained.resize(owned.size() - outgoing.size());
  std::vector<std::uint64_t> retained_ids;
  retained_ids.reserve(retained.size());
  for (std::size_t i = 0; i < owned.size(); ++i) {
    const auto m = marker_at(owned, i, particle_ids[i]);
    if (belongs_to_left(m) != is_left) continue;
    store(retained, retained_ids.size(), m);
    retained_ids.push_back(m.id);
  }
  std::vector<std::uint64_t> next_ids;
  auto next = merge_markers(retained, retained_ids, incoming, &next_ids);
  return {std::move(next), std::move(next_ids)};
}

}  // namespace flip::split_detail
