#include "wave_metrics.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <omp.h>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

namespace {

using namespace flip::wave;

void check(bool &passed, std::string_view metric, double value, double limit) {
    const bool ok = std::isfinite(value) && value <= limit;
    passed &= ok;
    std::cout << "  " << metric << ' ' << value << " <= " << limit
              << (ok ? " PASS\n" : " FAIL\n");
}

bool run(Case scenario, std::string_view name, std::ostream &csv) {
    using Clock = std::chrono::steady_clock;
    const auto initial = initial_particles(scenario);
    flip::Simulation whole;
    whole.particles = initial;
    flip::SplitSimulation split;
    split.reset(initial);
    PartitionError partition;
    Measurement start;
    start.add(initial);
    std::array<std::array<Comparison, 2>, 2> waves{};
    double split_seconds = 0, whole_seconds = 0;
    double seam_error = 0, divergence = 0, whole_divergence = 0;
    double volume_drift = 0, reference_drift = 0, volume_difference = 0;
    double flux = 0, impulse = 0, flux_balance = 0;
    double max_flux = 0, min_flux = 0, max_pressure_impulse = 0;
    double previous_marker_flux = 0, min_marker_step = 0, max_marker_step = 0;
    int exchanges = 0, peak_exchanges = 0;
    double early_reflection_error = 0;
    double momentum_error = 0, max_speed = 0, surface_error = 0, rest_height_error = 0;
    bool passed = true;
    constexpr double marker_volume = spacing * spacing * spacing;
    const double mass = initial.size() * marker_volume;
    const double speed = std::sqrt(gravity * depth);
    const double origin = scenario == Case::right ? 1 - source : source;
    const double far_wall = scenario == Case::right ? 0 : 1;
    const double initial_volume = start.volume();

    for (int step = 0; step <= steps; ++step) {
        const double t = step * double(dt);
        if (step > 0) {
            const auto advance = [](auto &simulation, double &seconds) {
                const auto begin = Clock::now();
                simulation.step(dt);
                seconds += std::chrono::duration<double>(Clock::now() - begin).count();
            };
            if (step % 2 == 0) {
                advance(split, split_seconds);
                advance(whole, whole_seconds);
            } else {
                advance(whole, whole_seconds);
                advance(split, split_seconds);
            }
            exchanges += split.pressure_exchanges();
            peak_exchanges = std::max(peak_exchanges, split.pressure_exchanges());
            const double step_flux = split.volume_flux();
            const double step_impulse = split.pressure_impulse();
            const double mismatch = split.flux_mismatch();
            const double split_divergence = split.max_divergence();
            passed &= std::isfinite(step_flux) && std::isfinite(step_impulse) &&
                      std::isfinite(mismatch) && std::isfinite(split_divergence);
            flux += step_flux;
            impulse += step_impulse;
            max_pressure_impulse = std::max(max_pressure_impulse, std::abs(step_impulse));
            max_flux = std::max(max_flux, step_flux);
            min_flux = std::min(min_flux, step_flux);
            seam_error = std::max(seam_error, mismatch);
            divergence = std::max(divergence, split_divergence);
            const double reference_divergence = whole.diagnostics().max_abs_divergence;
            whole_divergence = std::max(whole_divergence, reference_divergence);
        }

        Measurement joined, reference;
        joined.add(split.left(), -1);
        joined.add(split.right(), 1);
        reference.add(whole.particles);
        passed &= partition.compare(split, whole.particles, step);
        passed &= joined.valid && reference.valid &&
                  joined.count == initial.size() && reference.count == initial.size();
        const double joined_volume = joined.volume();
        const double reference_volume = reference.volume();
        volume_drift = std::max(volume_drift, std::abs(joined_volume - initial_volume));
        reference_drift = std::max(reference_drift, std::abs(reference_volume - initial_volume));
        volume_difference = std::max(volume_difference, std::abs(joined_volume - reference_volume));
        const double marker_flux = (double(joined.right_count) - start.right_count) * marker_volume;
        flux_balance = std::max(flux_balance, std::abs(flux - marker_flux));
        const double marker_step = marker_flux - previous_marker_flux;
        min_marker_step = std::min(min_marker_step, marker_step);
        max_marker_step = std::max(max_marker_step, marker_step);
        previous_marker_flux = marker_flux;
        max_speed = std::max(max_speed, joined.max_speed);

        // The combined seam traction cancels internally. Gravity is known.
        // The unsplit momentum minus gravity estimates external wall impulse
        // plus the reference solver's transfer error.
        std::array<double, 3> residual{};
        for (int axis = 0; axis < 3; ++axis)
            residual[axis] = joined.momentum[axis] - reference.momentum[axis];
        momentum_error = std::max(momentum_error, std::hypot(residual[0], residual[1], residual[2]));

        for (int probe = 0; probe < 2; ++probe) {
            const double x = probes[probe];
            const double split_height = joined.height(x);
            const double whole_height = reference.height(x);
            surface_error = std::max(surface_error, std::abs(split_height - whole_height));
            rest_height_error = std::max(rest_height_error, std::abs(split_height - depth));
            const double outbound = std::abs(x - origin) / speed;
            const double returning = (std::abs(far_wall - origin) + std::abs(far_wall - x)) / speed;
            const double boundary = (outbound + returning) / 2;
            // The reference sets the arrival and amplitude within each travel
            // window. Peak timing uses the largest absolute excursion.
            waves[probe][t >= boundary].record(t, split_height, whole_height);
            const int source_probe = scenario == Case::right ? 1 : 0;
            const double seam_return = (std::abs(0.5 - origin) + std::abs(0.5 - x)) / speed;
            if (probe == source_probe && t >= seam_return && t < returning - 2 * dx / speed)
                early_reflection_error = std::max(early_reflection_error,
                                                  std::abs(split_height - whole_height));
            csv << name << ',' << t << ',' << x << ',' << split_height << ',' << whole_height
                << ',' << joined_volume << ',' << reference_volume << ',' << flux << ','
                << marker_flux << ',' << impulse << ',' << joined.momentum[0] << ','
                << joined.momentum[1] << ',' << joined.momentum[2] << ','
                << reference.momentum[0] << ',' << reference.momentum[1] << ','
                << reference.momentum[2] << ',' << -mass * gravity * t << '\n';
        }
    }

    std::cout << name << ' ' << initial.size() << " markers, " << steps
              << " steps, dt " << dt << " s\n"
              << "  finite state, marker count and half-open ownership "
              << (passed ? "PASS\n" : "FAIL\n")
              << "  split and unsplit wall seconds per simulated second "
              << split_seconds / (steps * dt) << ' ' << whole_seconds / (steps * dt) << '\n'
              << "  pressure exchanges per step (mean, peak) "
              << double(exchanges) / steps << ' ' << peak_exchanges << '\n'
              << "  reference max divergence " << whole_divergence
              << ", peak absolute seam pressure impulse " << max_pressure_impulse << '\n';

    partition.report_first_difference(std::cout);
    check(passed, "max particle position difference", partition.position, 0);
    check(passed, "max particle velocity difference", partition.velocity, 0);

    // F1 tolerances are fixed in grid/depth/wave units. The surface estimator
    // has half-cell marker spacing. Allow half a cell of trace error and one
    // cell of mean height drift. A two-cell travel time allows peak sampling
    // error. Seam velocity and divergence limits resolve motion well below
    // the wave velocity scale, even after multiplying divergence by a cell.
    const double wave_velocity = crest * speed / depth;
    check(passed, "max seam velocity mismatch", seam_error, 0);
    check(passed, "max split divergence", divergence, 2e-4);
    check(passed, "max reconstructed volume drift", volume_drift, dx);
    check(passed, "max reconstructed volume difference", volume_difference, dx / 2);
    check(passed, "max integrated seam flux minus marker transport", flux_balance, dx / 2);
    check(passed, "max total momentum difference", momentum_error, 0.25 * mass * wave_velocity);
    check(passed, "max probe trace difference", surface_error, 0);
    std::cout << "  reference max volume drift " << reference_drift
              << ", seam step volume flux range " << min_flux << ' ' << max_flux << '\n';
    if (scenario == Case::rest) {
        check(passed, "rest max speed", max_speed, 0.05 * wave_velocity);
        check(passed, "rest max height change", rest_height_error, spacing / 4);
        check(passed, "rest max seam step volume", std::max(max_flux, -min_flux),
              0.05 * wave_velocity * depth * dt);
    } else {
        check(passed, "rightward flow above one marker volume", marker_volume, max_flux);
        check(passed, "leftward flow above one marker volume", marker_volume, -min_flux);
        check(passed, "rightward net marker crossing detected", marker_volume / 2, max_marker_step);
        check(passed, "leftward net marker crossing detected", marker_volume / 2, -min_marker_step);
        check(passed, "source probe error before wall return", early_reflection_error, dx / 2);
        for (int probe = 0; probe < 2; ++probe)
            for (int leg = 0; leg < 2; ++leg) {
                const auto &wave = waves[probe][leg];
                std::cout << "  probe " << probes[probe] << (leg == 0 ? " outbound" : " return")
                          << ", split/unsplit extrema at " << wave.split.time << '/' << wave.whole.time
                          << " s with heights " << wave.split.height << '/' << wave.whole.height
                          << ", max trace difference " << wave.trace_error << '\n';
                check(passed, "reference excursion detected", spacing / 8, std::abs(wave.whole.height));
                check(passed, "split excursion detected", spacing / 8, std::abs(wave.split.height));
                check(passed, "peak time difference", std::abs(wave.split.time - wave.whole.time), 2 * dx / speed);
                check(passed, "signed peak height difference",
                      std::abs(wave.split.height - wave.whole.height), dx / 4);
            }
    }
    std::cout << name << (passed ? " PASS\n" : " FAIL\n");
    return passed;
}

} // namespace

int main(int argc, char **argv) {
    try {
        if (argc > 3) throw std::invalid_argument("usage: flip_wave [output.csv] [all|rest|left|right]");
        const std::string_view selected = argc == 3 ? argv[2] : "all";
        if (selected != "all" && selected != "rest" && selected != "left" && selected != "right")
            throw std::invalid_argument("case must be all, rest, left or right");
        std::ofstream csv(argc >= 2 ? argv[1] : "wave.csv");
        csv.exceptions(std::ios::badbit | std::ios::failbit);
        csv << std::setprecision(10)
            << "case,time,probe_x,split_height,unsplit_height,split_volume,unsplit_volume,"
               "seam_volume,marker_volume,seam_pressure_impulse,split_px,split_py,split_pz,"
               "unsplit_px,unsplit_py,unsplit_pz,gravity_impulse_y\n";
        std::cout << std::setprecision(6) << "OpenMP max threads " << omp_get_max_threads() << '\n';
        bool passed = true;
        for (const auto &[scenario, name] : {std::pair{Case::rest, "rest"},
                                             std::pair{Case::left, "left"},
                                             std::pair{Case::right, "right"}})
            if (selected == "all" || selected == name)
                passed &= run(scenario, name, csv);
        csv.close();
        return passed ? 0 : 1;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 2;
    }
}
