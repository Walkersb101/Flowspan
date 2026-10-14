#include "flip/simulation.hpp"

#include <cmath>
#include <iostream>
#include <limits>
#include <omp.h>
#include <stdexcept>

namespace {
void check(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}
template<class F> void rejects(F operation) {
    bool rejected = false;
    try { operation(); } catch (const std::invalid_argument&) { rejected = true; }
    check(rejected, "Invalid input was accepted");
}
} // namespace

int main() {
    flip::Field3D field(2, 3, 4);
    check(field.values.size() == 24, "Field allocation size");
    field(1, 2, 3) = 7;
    check(field.values[23] == 7, "Field indexing");
    rejects([] { flip::Field3D invalid(0, 3, 4); });
    bool too_large = false;
    try { flip::Field3D invalid(std::numeric_limits<int>::max(),
                               std::numeric_limits<int>::max(), 4); }
    catch (const std::length_error&) { too_large = true; }
    check(too_large, "Oversized field was accepted");

    flip::Simulation serial, parallel;
    check(serial.particles.size() == 8000, "Seed particle count");
    check(serial.grid.u.nx == 33 && serial.grid.v.ny == 33 && serial.grid.w.nz == 33,
          "MAC face dimensions");
    rejects([&] { serial.step(0); });
    rejects([&] { serial.step(-1); });
    rejects([&] { serial.step(std::numeric_limits<float>::quiet_NaN()); });
    rejects([&] { serial.step(std::numeric_limits<float>::infinity()); });
    serial.particles.vx.pop_back();
    rejects([&] { serial.step(0.01f); });
    serial.reset();

    constexpr float dt = 1.0f / 120;
    const float y0 = serial.particles.y[0];
    omp_set_dynamic(0);
    omp_set_num_threads(1);
    serial.step(dt);
    check(std::abs(serial.particles.vy[0] + 9.81f * dt) < 1e-6f, "Gravity");
    check(std::abs(serial.particles.y[0] - (y0 - 9.81f * dt * dt)) < 1e-6f, "Advection");
    for (int i = 1; i < 240; ++i) serial.step(dt);
    omp_set_num_threads(4);
    for (int i = 0; i < 240; ++i) parallel.step(dt);
    check(serial.particles.x == parallel.particles.x && serial.particles.y == parallel.particles.y &&
          serial.particles.z == parallel.particles.z && serial.particles.vx == parallel.particles.vx &&
          serial.particles.vy == parallel.particles.vy && serial.particles.vz == parallel.particles.vz,
          "Single and multi-thread results differ");
    for (const auto* axis : {&parallel.particles.x, &parallel.particles.y, &parallel.particles.z})
        for (float value : *axis)
            check(std::isfinite(value) && value >= 0.01f && value <= 0.99f, "Box bounds");
    parallel.grid.u.values[0] = 2;
    parallel.reset();
    check(parallel.grid.u.values[0] == 0 && parallel.particles.y[0] == y0, "Reset");
    parallel.particles.resize(0);
    parallel.step(dt);
    std::cout << "Core checks passed (including 1 vs 4 threads)\n";
}
