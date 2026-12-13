#pragma once

#include "flip/split.hpp"
#include "flip/wave.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <ostream>
#include <vector>

namespace flip::wave {

struct Measurement {
    std::array<double, columns * columns> surface{};
    std::array<double, 3> momentum{};
    double max_speed = 0;
    std::size_t count = 0;
    std::size_t right_count = 0;
    bool valid = true;

    void add(const sim::Particles &p, int side = 0) {
        p.validate();
        count += p.size();
        for (std::size_t i = 0; i < p.size(); ++i) {
            const double x = p.x[i], y = p.y[i], z = p.z[i];
            const double u = p.vx[i], v = p.vy[i], w = p.vz[i];
            if (!(x >= 0 && x <= 1 && y >= 0 && y <= 1 && z >= 0 && z <= 1 &&
                  std::isfinite(u) && std::isfinite(v) && std::isfinite(w))) {
                valid = false;
                continue;
            }
            const bool right = x >= 0.5;
            right_count += right;
            valid &= !(side < 0 && right) && !(side > 0 && !right);
            const int ix = std::min(int(x / dx), columns - 1);
            const int iz = std::min(int(z / dx), columns - 1);
            auto &height = surface[iz * columns + ix];
            height = std::max(height, std::min(1.0, y + spacing / 2));
            constexpr double marker_mass = spacing * spacing * spacing;
            momentum[0] += marker_mass * u;
            momentum[1] += marker_mass * v;
            momentum[2] += marker_mass * w;
            max_speed = std::max(max_speed, std::sqrt(u*u + v*v + w*w));
        }
    }

    // Integrate the reconstructed surface over the unit footprint. This
    // assumes a connected shallow pool and measures volume separately from count.
    double volume() const {
        double result = 0;
        for (double height : surface) result += height * dx * dx;
        return result;
    }

    double height(double x) const {
        const int ix = int(x / dx);
        double result = 0;
        for (int iz = 0; iz < columns; ++iz)
            result += (surface[iz * columns + ix - 1] + surface[iz * columns + ix]) / (2 * columns);
        return result;
    }
};

// Attribute differences to the partition by comparing the same material
// marker on every step, even after it has changed owner.
struct PartitionError {
    std::vector<unsigned char> seen;
    double position = 0, velocity = 0;
    int first_difference = -1;

    void report_first_difference(std::ostream &output) const {
        if (first_difference >= 0)
            output << "  first particle difference at step " << first_difference << '\n';
    }

    bool compare(const flip::SplitSimulation &split, const sim::Particles &reference, int step) {
        seen.assign(reference.size(), 0);
        for (bool left : {true, false}) {
            const auto &domain = split.domain(left);
            const auto &p = domain.particles();
            const auto &ids = domain.ids();
            if (ids.size() != p.size()) return false;
            for (std::size_t i = 0; i < ids.size(); ++i) {
                const auto id = ids[i];
                if (id >= seen.size() || seen[id]) return false;
                seen[id] = 1;
                const auto error = [&](auto component) {
                    return std::abs(double((p.*component)[i]) - (reference.*component)[id]);
                };
                using P = sim::Particles;
                position = std::max({position, error(&P::x), error(&P::y), error(&P::z)});
                velocity = std::max({velocity, error(&P::vx), error(&P::vy), error(&P::vz)});
            }
        }
        if (first_difference < 0 && (position > 0 || velocity > 0)) first_difference = step;
        return std::ranges::all_of(seen, [](auto value) { return value == 1; });
    }
};

struct Peak {
    double height = 0;
    double time = 0;

    void record(double t, double h) {
        if (std::abs(h) > std::abs(height)) {
            height = h;
            time = t;
        }
    }
};

struct Comparison {
    Peak split;
    Peak whole;
    double trace_error = 0;

    void record(double t, double split_height, double whole_height) {
        split.record(t, split_height - depth);
        whole.record(t, whole_height - depth);
        trace_error = std::max(trace_error, std::abs(split_height - whole_height));
    }
};

} // namespace flip::wave
