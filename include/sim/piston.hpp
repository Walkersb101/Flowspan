#pragma once

#include <cmath>
#include <stdexcept>

namespace sim {

// A rigid body constrained to one translation axis. Position (m), velocity
// (m/s) and applied force (N) are signed along the same positive axis.
class Piston {
public:
    Piston(double mass_kg, double position_m = 0, double velocity_m_per_s = 0)
        : mass(mass_kg), position(position_m), velocity(velocity_m_per_s) {
        if (!(mass > 0) || !std::isfinite(mass) ||
            !std::isfinite(position) || !std::isfinite(velocity))
            throw std::invalid_argument("Invalid piston mass or initial state");
    }

    double position_m() const { return position; }
    double velocity_m_per_s() const { return velocity; }

    // Integrate x'' = F/m exactly when F is constant over the local step.
    void step(double dt_seconds, double force_newtons) {
        if (!(dt_seconds > 0) || !std::isfinite(dt_seconds) || !std::isfinite(force_newtons))
            throw std::invalid_argument("Invalid piston step or force");
        const double velocity_change = (force_newtons / mass) * dt_seconds;
        const double next_velocity = velocity + velocity_change;
        const double next_position = position + (velocity + 0.5 * velocity_change) * dt_seconds;
        if (!std::isfinite(next_position) || !std::isfinite(next_velocity))
            throw std::overflow_error("Piston state exceeds finite range");
        position = next_position;
        velocity = next_velocity;
    }

private:
    double mass;
    double position;
    double velocity;
};

} // namespace sim
