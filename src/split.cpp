#include "flip/split.hpp"
#include "flip/pressure_batch.hpp"
#include "free_surface_projection.hpp"

#include <algorithm>
#include <bit>
#include <cassert>
#include <cmath>
#include <condition_variable>
#include <cstring>
#include <exception>
#include <limits>
#include <mutex>
#include <omp.h>
#include <optional>
#include <stdexcept>
#include <thread>

namespace flip {
namespace {
constexpr int n = MacGrid::resolution;
constexpr int half = n / 2;
constexpr int halo = 2;
constexpr int width = half + halo;
constexpr int color_steps = 2 * pressure_batch;
constexpr int pressure_width = half + color_steps;
static_assert(pressure_batch > 0 && free_surface::residual_interval % pressure_batch == 0);
static_assert(free_surface::max_sweeps % free_surface::residual_interval == 0);
static_assert(color_steps <= half);
constexpr float h = MacGrid::spacing;
constexpr float seam_x = half * h;
static_assert(n % 2 == 0 && halo < half);

struct Marker {
    std::uint64_t id;
    float x, y, z, vx, vy, vz;
};
static_assert(sizeof(Marker) == sizeof(std::uint64_t) + 6 * sizeof(float));

Marker marker_at(const Particles &p, std::size_t i, std::uint64_t id) {
    return {id, p.x[i], p.y[i], p.z[i], p.vx[i], p.vy[i], p.vz[i]};
}

void store(Particles &p, std::size_t i, const Marker &m) {
    p.x[i] = m.x;
    p.y[i] = m.y;
    p.z[i] = m.z;
    p.vx[i] = m.vx;
    p.vy[i] = m.vy;
    p.vz[i] = m.vz;
}

bool valid(const Marker &m) {
    for (float x : {m.x, m.y, m.z})
        if (!(x >= 0 && x <= 1)) return false;
    return std::isfinite(m.vx) && std::isfinite(m.vy) && std::isfinite(m.vz);
}

bool belongs_to_left(const Marker &m) { return m.x < seam_x; }

template<class Predicate>
std::vector<Marker> select(const Particles &p, const std::vector<std::uint64_t> &ids,
                           Predicate keep) {
    std::vector<Marker> selected;
    for (std::size_t i = 0; i < ids.size(); ++i)
        if (keep(p.x[i])) selected.push_back(marker_at(p, i, ids[i]));
    return selected;
}

// Stable IDs establish the unsplit deposition order, including across the join.
Particles merge_markers(const Particles &local, const std::vector<std::uint64_t> &local_ids,
                        std::span<const Marker> remote, std::vector<std::uint64_t> *ids = nullptr) {
    Particles result;
    result.resize(local_ids.size() + remote.size());
    if (ids) ids->resize(result.size());
    std::size_t a = 0, b = 0;
    for (std::size_t i = 0; i < result.size(); ++i) {
        if (a < local_ids.size() && b < remote.size() && local_ids[a] == remote[b].id)
            throw std::runtime_error("Peer sent a locally owned particle ID");
        const bool use_local = b == remote.size() ||
            (a < local_ids.size() && local_ids[a] < remote[b].id);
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

// Byte payloads use the native representations of fixed-width integers and
// floats. Peers must use the same byte order and floating-point representation.
// The sequence identifies every exchange, including each pressure batch.
class StepExchange {
public:
    StepExchange(Exchange &transport, std::uint64_t step, bool left)
        : transport(transport), step(step), left(left) {}

    template<class T>
    void swap(Stage stage, std::span<const T> local, std::vector<T> &remote,
              std::optional<std::size_t> expected = {}) {
        const auto payload = swap_bytes(stage, std::as_bytes(local));
        if (payload.size() % sizeof(T) || (expected && payload.size() / sizeof(T) != *expected))
            throw std::runtime_error("Split peer sent an unexpected sample count");
        remote.resize(payload.size() / sizeof(T));
        if (!payload.empty()) std::memcpy(remote.data(), payload.data(), payload.size());
    }

    template<class T, std::size_t count>
    auto swap(Stage stage, const std::array<T, count> &local) {
        const auto payload = swap_bytes(stage, std::as_bytes(std::span{local}));
        std::array<T, count> result;
        if (payload.size() != count * sizeof(T))
            throw std::runtime_error("Split peer sent an unexpected sample count");
        std::memcpy(result.data(), payload.data(), count * sizeof(T));
        return result;
    }

private:
    std::span<const std::byte> swap_bytes(Stage stage, std::span<const std::byte> local) {
        const Header header{step, sequence++, static_cast<std::uint64_t>(stage), left};
        outgoing.resize(sizeof(header) + local.size_bytes());
        std::memcpy(outgoing.data(), header.data(), sizeof(header));
        if (!local.empty())
            std::memcpy(outgoing.data() + sizeof(header), local.data(), local.size_bytes());
        incoming.clear();
        transport.swap(stage, outgoing, incoming);
        if (incoming.size() < sizeof(header))
            throw std::runtime_error("Invalid split exchange payload size");
        Header peer;
        std::memcpy(peer.data(), incoming.data(), sizeof(peer));
        if (peer != Header{step, header[1], header[2], !left})
            throw std::runtime_error("Split peer disagrees on step, stage, sequence or side");
        return std::span<const std::byte>{incoming}.subspan(sizeof(header));
    }

    using Header = std::array<std::uint64_t, 4>;
    Exchange &transport;
    std::uint64_t step, sequence = 0;
    bool left;
    std::vector<std::byte> outgoing, incoming;
};

template<class Visit>
void visit_columns(int first, int count, const sim::Lattice3D &lattice, Visit visit) {
    for (int k = 0; k < lattice.nz; ++k)
        for (int j = 0; j < lattice.ny; ++j)
            for (int i = first; i < first + count; ++i)
                visit(i, j, k);
}

void exchange_masks(MacGrid &grid, bool left, StepExchange &exchange) {
    std::vector<std::uint8_t> local, peer;
    local.reserve(halo * n * n);
    visit_columns(left ? half - halo : halo, halo, grid.cells, [&](int i, int j, int k) {
        local.push_back(grid.cell_types[grid.pressure.index(i, j, k)] == CellType::fluid);
    });
    exchange.swap(Stage::velocity, std::span<const std::uint8_t>{local}, peer, local.size());
    std::size_t index = 0;
    visit_columns(left ? half : 0, halo, grid.cells, [&](int i, int j, int k) {
        grid.cell_types[grid.pressure.index(i, j, k)] = peer[index++] ? CellType::fluid : CellType::air;
    });
}

// The left domain owns the shared u face. Send owner columns, including
// tangential components, for extrapolation and grid-to-particle interpolation.
double exchange_velocity(MacGrid &grid, bool left, StepExchange &exchange) {
    double mismatch = 0;
    auto &[u, v, w] = grid.velocity;
    const auto fields = {&u, &v, &w};
    std::vector<float> local, peer;
    local.reserve(halo * n * (3 * n + 2) + n * n);
    for (auto *field : fields) {
        const bool normal = field == &u;
        const int first = left ? half - halo : halo + normal;
        visit_columns(first, halo + (left && normal), field->lattice, [&](int i, int j, int k) {
            local.push_back((*field)(i, j, k));
        });
    }
    const std::size_t expected = left ? local.size() - n * n : local.size() + n * n;
    exchange.swap(Stage::velocity, std::span<const float>{local}, peer, expected);
    std::size_t index = 0;
    for (auto *field : fields) {
        const bool normal = field == &u;
        const int first = left ? half + normal : 0;
        visit_columns(first, halo + (!left && normal), field->lattice, [&](int i, int j, int k) {
            if (!left && normal && i == halo) {
                const auto cell = grid.pressure.index(i, j, k);
                if (grid.cell_types[cell] == CellType::fluid && grid.cell_types[cell - 1] == CellType::fluid)
                    mismatch = std::max(mismatch, std::abs(double(u(i, j, k)) - peer[index]));
            }
            (*field)(i, j, k) = peer[index++];
        });
    }
    return mismatch;
}

struct ProjectionResult {
    int exchanges = 0;
    double volume = 0, impulse = 0;
};

class LocalProjection {
public:
    LocalProjection(MacGrid &grid, bool left)
        : grid(grid), left_side(left), begin(left ? 0 : color_steps),
          end(begin + half), seam_cell(left ? end - 1 : begin),
          ghost_cell(left ? end : begin - 1), grid_offset(left ? 0 : color_steps - halo),
          p(pressure_batch == 1 ? grid.pressure.values : wide_pressure),
          source(pressure_batch == 1 ? grid.divergence.values : wide_source),
          masks(pressure_batch == 1 ? grid.cell_types : wide_masks) {
        if constexpr (pressure_batch > 1) {
            const int size = pressure_width * n * n;
            p.resize(size);
            source.resize(size);
            masks.resize(size, CellType::air);
            // Seam diagnostics also use the mask when projection is skipped.
            visit_columns(ghost_cell, 1, grid.cells, [&](int i, int j, int k) {
                masks[index(i, j, k)] = grid.cell_types[grid.pressure.index(i - grid_offset, j, k)];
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

    ProjectionResult solve(float dt, StepExchange &exchange) {
        using namespace free_surface;
        const int local_count = static_cast<int>(active[0].size() + active[1].size());
        const auto [peer_count, peer_residual] =
            exchange.swap(Stage::convergence, std::array{float(local_count), initial_residual});
        const float initial = std::max(initial_residual, peer_residual);
        if (!std::isfinite(initial))
            throw std::runtime_error("Nonfinite split pressure source");
        const float tolerance = std::max(absolute_tolerance, relative_tolerance * initial);
        const auto correction = correction_factors(local_count + static_cast<int>(peer_count));
        ProjectionResult result;
        if (initial > tolerance) {
            // As in the unsplit projection, use the last iterate at the
            // sweep cap. Both domains use the same global stopping decision.
            result.exchanges += prepare_pressure_halo(exchange);
            // Both colors start at zero on both peers for the first batch.

            const auto relax = [&](const std::vector<Stencil> &cells) {
                for (const auto &stencil : cells)
                    p[stencil.cell] += correction[stencil.diagonal] * error(stencil);
            };
            for (int sweep = pressure_batch; sweep <= max_sweeps; sweep += pressure_batch) {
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
                exchange_samples(p, owned_pressure, ghost_pressure, exchange);
                ++result.exchanges;
                if (sweep % residual_interval == 0) {
                    float residual = 0;
                    for (const auto &color : active)
                        for (const auto &stencil : color)
                            residual = residual_max(residual, error(stencil));
                    const float peer = exchange.swap(Stage::convergence, std::array{residual})[0];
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
                        result.volume += grid.velocity.u(end - grid_offset, j, k) * double(dt) * h * h;
                    // Average center pressures on wet/wet faces. The right
                    // domain receives the positive x impulse at unit density.
                    if (wet(local) && wet(remote))
                        result.impulse += 0.5 * (double(p[local]) + p[remote]) * h * h * h * h;
                }
        }
        return result;
    }

    double max_divergence() const {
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

private:
    struct Stencil {
        int cell, diagonal;
        std::array<int, 6> neighbors;
    };

    static float residual_max(float maximum, float value) {
        return std::isfinite(value) ? std::max(maximum, std::abs(value))
                                    : std::numeric_limits<float>::infinity();
    }

    static int index(int i, int j, int k) { return (k * n + j) * pressure_width + i; }

    bool wet(int cell) const { return masks[cell] == CellType::fluid; }

    float error(const Stencil &stencil) const {
        return free_surface::pressure_error(p, stencil.cell, stencil.neighbors, source[stencil.cell]);
    }

    int color(int i, int j, int k) const {
        const int global_i = i + (left_side ? 0 : half - color_steps);
        return (global_i + j + k) % 2;
    }

    Stencil make_stencil(int i, int j, int k, int cell) const {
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
             j > 0 ? cell - pressure_width : cell, j < n - 1 ? cell + pressure_width : cell,
             k > 0 ? cell - pressure_width * n : cell, k < n - 1 ? cell + pressure_width * n : cell},
        };
    }

    int prepare_pressure_halo(StepExchange &exchange) {
        const int outward = ghost_cell - seam_cell;
        // Both peers enumerate matching columns from the seam outward.
        if constexpr (pressure_batch > 1) {
            std::vector<std::uint8_t> local, peer;
            local.reserve(color_steps * n * n);
            for (int depth = 0; depth < color_steps; ++depth)
                visit_columns(seam_cell - outward * depth, 1, grid.cells, [&](int i, int j, int k) {
                    local.push_back(wet(index(i, j, k)));
                });
            exchange.swap(Stage::pressure, std::span<const std::uint8_t>{local}, peer, local.size());
            std::size_t sample = 0;
            for (int depth = 0; depth < color_steps; ++depth)
                visit_columns(ghost_cell + outward * depth, 1, grid.cells, [&](int i, int j, int k) {
                    masks[index(i, j, k)] = peer[sample++] ? CellType::fluid : CellType::air;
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
            visit_columns(seam_cell - outward * depth, 1, grid.cells, [&](int i, int j, int k) {
                const int cell = index(i, j, k);
                if (!wet(cell)) return;
                const int parity = color(i, j, k);
                if (needs_pressure(parity))
                    owned_pressure.push_back(cell);
                if (needs_source(parity))
                    owned_source.push_back(cell);
            });
            visit_columns(ghost_cell + outward * depth, 1, grid.cells, [&](int i, int j, int k) {
                const int cell = index(i, j, k);
                if (!wet(cell)) return;
                const int parity = color(i, j, k);
                if (needs_pressure(parity))
                    ghost_pressure.push_back(cell);
                if (needs_source(parity)) {
                    ghost_source.push_back(cell);
                    ghost_active[depth][parity].push_back(make_stencil(i, j, k, cell));
                }
            });
        }
        exchange_samples(source, owned_source, ghost_source, exchange);
        return pressure_batch == 1 ? 1 : 2;
    }

    void exchange_samples(std::vector<float> &field, const std::vector<int> &owned,
                          const std::vector<int> &ghost, StepExchange &exchange) {
        outgoing.resize(owned.size());
        for (std::size_t i = 0; i < owned.size(); ++i)
            outgoing[i] = field[owned[i]];
        exchange.swap(Stage::pressure, std::span<const float>{outgoing}, incoming, ghost.size());
        for (std::size_t i = 0; i < ghost.size(); ++i)
            field[ghost[i]] = incoming[i];
    }

    void apply_velocity_correction() {
        auto &[u, v, w] = grid.velocity;
        for (const auto &color : active)
            for (const auto &stencil : color) {
                const int cell = stencil.cell;
                const int i = cell % pressure_width - grid_offset;
                const int j = cell / pressure_width % n, k = cell / (pressure_width * n);
                const auto &[left, right, bottom, top, back, front] = stencil.neighbors;
                // The right domain independently predicts the seam velocity
                // for comparison before the left owner's value replaces it.
                if (left != cell) u(i, j, k) -= h * (p[cell] - p[left]);
                if (bottom != cell) v(i, j, k) -= h * (p[cell] - p[bottom]);
                if (back != cell) w(i, j, k) -= h * (p[cell] - p[back]);
                if (right != cell && !wet(right)) u(i + 1, j, k) -= h * (p[right] - p[cell]);
                if (top != cell && !wet(top)) v(i, j + 1, k) -= h * (p[top] - p[cell]);
                if (front != cell && !wet(front)) w(i, j, k + 1) -= h * (p[front] - p[cell]);
            }

        // At a wet right seam cell, its negative face belongs to the left
        // rank. Use exactly the correction that cell would apply in the tank.
        if (left_side)
            for (int k = 0; k < n; ++k)
                for (int j = 0; j < n; ++j) {
                    const int remote = index(ghost_cell, j, k);
                    if (wet(remote))
                        u(end - grid_offset, j, k) -= h * (p[remote] - p[remote - 1]);
                }
    }

    MacGrid &grid;
    bool left_side;
    int begin, end, seam_cell, ghost_cell, grid_offset;
    // Pressure in dt * physical pressure / h², with fixed source and masks
    // for the lifetime of this timestep's projection.
    std::vector<float> wide_pressure, wide_source;
    std::vector<CellType> wide_masks;
    std::vector<float> &p, &source;
    std::vector<CellType> &masks;
    float initial_residual = 0;
    std::array<std::vector<Stencil>, 2> active;
    std::array<std::array<std::vector<Stencil>, 2>, color_steps - 1> ghost_active;
    std::vector<int> owned_pressure, ghost_pressure;
    std::vector<float> outgoing, incoming;
};

struct Rendezvous {
    struct Message { Stage stage; std::vector<std::byte> bytes; };
    std::mutex mutex;
    std::condition_variable ready;
    std::array<std::optional<Message>, 2> mailbox;
    std::exception_ptr failure;

    void cancel(std::exception_ptr error) {
        const std::lock_guard lock(mutex);
        if (!failure) failure = error;
        ready.notify_all();
    }
};

class InProcessExchange final : public Exchange {
public:
    InProcessExchange(Rendezvous &link, int side) : link(link), side(side) {}

    void swap(Stage stage, std::span<const std::byte> outgoing,
              std::vector<std::byte> &incoming) override {
        std::unique_lock lock(link.mutex);
        auto &send = link.mailbox[side];
        auto &receive = link.mailbox[1 - side];
        link.ready.wait(lock, [&] { return link.failure || !send; });
        if (link.failure) std::rethrow_exception(link.failure);
        send.emplace(Rendezvous::Message{stage, {outgoing.begin(), outgoing.end()}});
        link.ready.notify_all();
        link.ready.wait(lock, [&] { return link.failure || receive.has_value(); });
        if (link.failure) std::rethrow_exception(link.failure);
        if (receive->stage != stage)
            throw std::runtime_error("Local split endpoints disagree on exchange stage");
        incoming = std::move(receive->bytes);
        receive.reset();
        link.ready.notify_all();
    }

private:
    Rendezvous &link;
    int side;
};

} // namespace

LocalDomain::LocalDomain(bool left)
    : is_left(left), simulation({width, n, n, h, {left ? 0 : seam_x - halo * h, 0, 0}}) {}

void LocalDomain::reset(const Particles &global) {
    global.validate();
    std::vector<Marker> owned;
    for (std::size_t i = 0; i < global.size(); ++i) {
        const auto m = marker_at(global, i, i);
        if (!valid(m)) throw std::invalid_argument("Split requires in-domain positions and finite velocities");
        if (belongs_to_left(m) == is_left) owned.push_back(m);
    }
    simulation.particles = merge_markers({}, {}, owned, &particle_ids);
    simulation.grid.clear();
    step_index = 0;
    last_exchanges = 0;
    last_mismatch = last_max_divergence = last_volume_flux = last_pressure_impulse = 0;
    last_advected_momentum = {};
}

void LocalDomain::step(float dt, Exchange &transport) {
    StepExchange exchange(transport, step_index, is_left);
    const bool valid_dt = std::isfinite(dt) && dt > 0;
    // Exchange the dt before either peer starts modifying its working grid.
    const auto time_step = std::array{valid_dt ? std::bit_cast<std::uint32_t>(dt) : 0u};
    const auto peer_step = exchange.swap(Stage::convergence, time_step);
    if (!valid_dt || peer_step != time_step)
        throw std::invalid_argument("Split peers require the same finite, positive time step");

    auto &grid = simulation.grid;
    auto &owned = simulation.particles;
    grid.clear();
    {
        // Two ghost cell columns, plus a margin for the transfer stencil.
        const auto nearby = select(owned, particle_ids, [&](float x) {
            return is_left ? x >= seam_x - (halo + 1) * h : x < seam_x + (halo + 1) * h;
        });
        std::vector<Marker> ghosts;
        exchange.swap(Stage::particles, std::span<const Marker>{nearby}, ghosts);
        validate_markers(ghosts, !is_left);
        simulation.scatter_particles(merge_markers(owned, particle_ids, ghosts), false);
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
        std::array<double, 3> momentum{};
        const double sign = is_left ? 1 : -1;
        bool markers_valid = true;
        for (std::size_t i = 0; i < owned.size(); ++i) {
            const auto m = marker_at(owned, i, particle_ids[i]);
            // Advection can cross the physical walls. Finite coordinates
            // are enough here; the physical collision then clamps them.
            markers_valid &= std::isfinite(m.x) && std::isfinite(m.y) && std::isfinite(m.z) &&
                             std::isfinite(m.vx) && std::isfinite(m.vy) && std::isfinite(m.vz);
            if (belongs_to_left(m) == is_left) continue;
            momentum[0] += sign * m.vx;
            momentum[1] += sign * m.vy;
            momentum[2] += sign * m.vz;
        }

        const auto [peer_markers_valid] =
            exchange.swap(Stage::convergence, std::array{std::uint8_t(markers_valid)});
        if (!markers_valid || !peer_markers_valid)
            throw std::runtime_error("Nonfinite particle state after split advection");

        simulation.collide_with_box();
        const auto outgoing = select(owned, particle_ids, [&](float x) {
            return (x < seam_x) != is_left;
        });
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

SplitSimulation::SplitSimulation() : left_domain(true), right_domain(false) {}

void SplitSimulation::reset(const Particles &particles) {
    left_domain.reset(particles);
    right_domain.reset(particles);
}

void SplitSimulation::step(float dt) {
    if (!std::isfinite(dt) || dt <= 0)
        throw std::invalid_argument("Time step must be finite and positive");

    Rendezvous link;
    const int workers = omp_get_max_threads();
    const int dynamic = omp_get_dynamic();
    std::jthread right([&] {
        omp_set_num_threads(workers);
        omp_set_dynamic(dynamic);
        InProcessExchange exchange(link, 1);
        try {
            right_domain.step(dt, exchange);
        } catch (...) {
            link.cancel(std::current_exception());
        }
    });
    InProcessExchange exchange(link, 0);
    try {
        left_domain.step(dt, exchange);
    } catch (...) {
        link.cancel(std::current_exception());
    }
    right.join();
    if (link.failure) std::rethrow_exception(link.failure);
}

} // namespace flip
