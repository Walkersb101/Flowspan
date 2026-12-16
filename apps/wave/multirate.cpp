#include "flip/multirate.hpp"

#include <charconv>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <string_view>

#include "flip/timestep_blend.hpp"
#include "metrics.hpp"

namespace {
int positive_count(std::string_view input) {
  int value = 0;
  const auto [end, error] =
      std::from_chars(input.data(), input.data() + input.size(), value);
  if (error != std::errc{} || end != input.data() + input.size() || value <= 0)
    throw std::invalid_argument("Expected a positive integer");
  return value;
}

double positive_number(std::string_view input) {
  double value = 0;
  const auto [end, error] =
      std::from_chars(input.data(), input.data() + input.size(), value);
  if (error != std::errc{} || end != input.data() + input.size() ||
      !(value > 0 && std::isfinite(value)))
    throw std::invalid_argument("Expected a positive finite number");
  return value;
}

using flip::wave::Case;
Case scenario(std::string_view name) {
  if (name == "rest") return Case::rest;
  if (name == "left") return Case::left;
  if (name == "right") return Case::right;
  throw std::invalid_argument("Expected rest, left or right");
}
// A normalized triangular footprint measures liquid volume per horizontal
// area. It changes continuously when markers move between columns.
auto volume_heights(const flip::Particles &particles) {
  std::array<double, 2> heights{};
  constexpr double width = 2 * flip::wave::dx;
  constexpr double marker_volume =
      flip::wave::spacing * flip::wave::spacing * flip::wave::spacing;
  for (float x : particles.x)
    for (std::size_t i = 0; i < heights.size(); ++i)
      heights[i] +=
          marker_volume / width *
          std::max(0., 1. - std::abs(x - flip::wave::probes[i]) / width);
  return heights;
}

// Produce an independent control at fixed sample times. Its timestep is
// selected independently of both coupled runs and their retry histories.
void run_reference(Case selected, int steps_per_sample, int samples) {
  flip::Simulation reference;
  reference.particles = flip::wave::initial_particles(selected);
  constexpr double samples_per_second = 120;
  const float dt =
      static_cast<float>(1.0 / (samples_per_second * steps_per_sample));
  reference.flip_ratio = flip::timestep_flip_ratio(reference.flip_ratio, dt);
  std::cout << "time,left_reference,right_reference,max_speed,divergence,"
               "left_volume_reference,right_volume_reference\n"
            << std::setprecision(12);
  for (int i = 0; i < samples; ++i) {
    for (int j = 0; j < steps_per_sample; ++j) reference.step_reference(dt);
    flip::wave::Measurement expected;
    expected.add(reference.particles);
    const auto diagnostics = reference.diagnostics();
    const auto bulk = volume_heights(reference.particles);
    std::cout << (i + 1) / samples_per_second << ',' << expected.height(0.375)
              << ',' << expected.height(0.625) << ',' << diagnostics.max_speed
              << ',' << diagnostics.max_abs_divergence << ',' << bulk[0] << ','
              << bulk[1] << '\n';
  }
}

}  // namespace

int main(int argc, char **argv) {
  try {
    if (argc == 5 && std::string_view(argv[1]) == "--reference") {
      run_reference(scenario(argv[2]), positive_count(argv[3]),
                    positive_count(argv[4]));
      return 0;
    }
    if (argc != 6 && argc != 7)
      throw std::invalid_argument(
          "Usage: flip_multirate_wave CASE LEFT_STEPS RIGHT_STEPS WINDOWS "
          "WINDOW_SUBDIVISION [PRESSURE_TOLERANCE]\n"
          "       flip_multirate_wave --reference CASE STEPS_PER_SAMPLE "
          "SAMPLES");
    const auto initial = flip::wave::initial_particles(scenario(argv[1]));
    const int left_steps = positive_count(argv[2]);
    const int right_steps = positive_count(argv[3]);
    const int windows = positive_count(argv[4]);
    const double window = (1.0 / 120) / positive_count(argv[5]);
    const double pressure_tolerance =
        argc == 7 ? positive_number(argv[6]) : 0.006;
    flip::MultirateSimulation coupled;
    flip::Simulation reference;
    coupled.reset(initial);
    reference.particles = initial;
    double solver_seconds = 0;
    std::cout
        << "time,left_height,right_height,left_reference,right_reference,"
           "volume,reference_volume,volume_transfer,volume_mismatch,"
           "pressure_impulse,interface_pressure_residual,divergence,iterations,"
           "crossings,"
           "left_steps,right_steps,left_volume_height,right_volume_height,"
           "left_volume_reference,right_volume_reference\n"
        << std::setprecision(12);
    for (int i = 0; i < windows; ++i) {
      const auto start = std::chrono::steady_clock::now();
      const auto step = coupled.advance_with_retry(window, window / left_steps,
                                                   window / right_steps, 48,
                                                   pressure_tolerance);
      const std::chrono::duration<double> elapsed =
          std::chrono::steady_clock::now() - start;
      solver_seconds += elapsed.count();
      if (!step.accepted) {
        std::cerr << "Rejected window at " << coupled.time_seconds()
                  << " s with specific pressure residual "
                  << step.interface_pressure_residual << '\n';
        return 1;
      }
      const auto fine_steps =
          2 * std::max(step.local_steps[0], step.local_steps[1]);
      const float dt = static_cast<float>(step.duration_seconds / fine_steps);
      reference.flip_ratio = flip::timestep_flip_ratio(0.95f, dt);
      for (std::size_t j = 0; j < fine_steps; ++j) reference.step_reference(dt);
      flip::wave::Measurement actual, expected;
      actual.add(coupled.domain(true).particles(), -1);
      actual.add(coupled.domain(false).particles(), 1);
      expected.add(reference.particles);
      if (!actual.valid || actual.count != expected.count)
        throw std::runtime_error("Invalid marker state after multirate window");
      const auto left_bulk = volume_heights(coupled.domain(true).particles());
      const auto right_bulk = volume_heights(coupled.domain(false).particles());
      const auto reference_bulk = volume_heights(reference.particles);
      std::cout << coupled.time_seconds() << ',' << actual.height(0.375) << ','
                << actual.height(0.625) << ',' << expected.height(0.375) << ','
                << expected.height(0.625) << ',' << actual.volume() << ','
                << expected.volume() << ',' << step.volume_m3 << ','
                << step.volume_mismatch_m3 << ',' << step.pressure_impulse_n_s
                << ',' << step.interface_pressure_residual << ','
                << step.max_divergence << ',' << step.iterations << ','
                << step.crossings << ',' << step.local_steps[0] << ','
                << step.local_steps[1] << ',' << left_bulk[0] + right_bulk[0]
                << ',' << left_bulk[1] + right_bulk[1] << ','
                << reference_bulk[0] << ',' << reference_bulk[1] << '\n';
    }
    std::cerr << solver_seconds / coupled.time_seconds()
              << " wall seconds per simulated second\n";
  } catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
