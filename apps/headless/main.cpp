#include <omp.h>

#include <array>
#include <charconv>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>

#include "flip/simulation.hpp"
#include "sim/log.hpp"
#include "sim/scene_config.hpp"
#include "sim/telemetry.hpp"
#include "sync/time_coordinator.hpp"

int main(int argc, char **argv) {
  int max_frames = -1;
  std::optional<std::filesystem::path> telemetry_path;
  for (int i = 1; i < argc; ++i) {
    const std::string_view arg(argv[i]);
    if (arg == "--frames" && i + 1 < argc) {
      const std::string_view frames_arg(argv[++i]);
      int parsed = 0;
      const auto [ptr, ec] = std::from_chars(
          frames_arg.data(), frames_arg.data() + frames_arg.size(), parsed);
      if (ec != std::errc{} || ptr != frames_arg.data() + frames_arg.size() ||
          parsed <= 0) {
        FLOWSPAN_LOG_ERROR("--frames must be a positive integer");
        return 2;
      }
      max_frames = parsed;
    } else if (arg == "--telemetry" && i + 1 < argc) {
      telemetry_path = std::filesystem::path(argv[++i]);
    } else if (arg == "--log-level" && i + 1 < argc) {
      try {
        sim::log::set_level(argv[++i]);
      } catch (const std::exception &ex) {
        FLOWSPAN_LOG_ERROR("{}", ex.what());
        return 2;
      }
    } else {
      FLOWSPAN_LOG_ERROR(
          "Usage: flip_headless [--frames N] [--telemetry PATH] [--log-level "
          "LEVEL]");
      return 2;
    }
  }

  std::optional<sim::telemetry::ScopedTelemetrySink> telemetry_guard;
  if (telemetry_path) {
#if FLOWSPAN_ENABLE_TELEMETRY
    try {
      telemetry_guard.emplace(
          std::make_shared<sim::telemetry::JsonlTelemetrySink>(
              *telemetry_path));
    } catch (const std::exception &ex) {
      FLOWSPAN_LOG_ERROR("{}", ex.what());
      return 2;
    }
#else
    FLOWSPAN_LOG_ERROR(
        "--telemetry requested, but this build has telemetry disabled");
    return 2;
#endif
  }

  const auto cfg = sim::SceneConfig::default_dam_break();
  cfg.validate();
  const int total_frames = max_frames > 0 ? max_frames : cfg.total_frames;
  const auto &domain = cfg.fluid_domains.front();
  flip::Simulation simulation(domain.lattice);
  simulation.gravity = domain.transform.vector_to_local(cfg.gravity_ms2);
  simulation.transfer_mode =
      domain.use_apic ? flip::TransferMode::apic : flip::TransferMode::flip;
  simulation.flip_ratio = domain.flip_ratio;
  simulation.vorticity_confinement = domain.vorticity_confinement;
  simulation.reset();

  FLOWSPAN_LOG_INFO("flip_headless: {} particles, {} frames, {} max threads",
                    simulation.particles.size(), total_frames,
                    omp_get_max_threads());

  const double step_dt = double(cfg.frame_dt_s) / domain.substeps_per_window;
  sim::sync::TimeCoordinator coordinator;
  coordinator.add_participant({
      .name = domain.name,
      .fixed_step = true,
      .fixed_dt_s = step_dt,
      .max_substeps = domain.substeps_per_window,
  });
  double time_s = 0.0;
  const auto start = std::chrono::steady_clock::now();
  for (int frame = 0; frame < total_frames; ++frame) {
    std::chrono::steady_clock::time_point frame_start{};
    const bool telemetry_active = sim::telemetry::is_active();
    if (telemetry_active) {
      frame_start = std::chrono::steady_clock::now();
    }
    const auto plan = coordinator.plan_window(time_s, cfg.frame_dt_s, {{}});
    const auto &water = plan.participants.front();
    for (int step = 0; step < water.substeps; ++step)
      simulation.step(static_cast<float>(water.step_dt_s));
    time_s = plan.window.end_seconds;
    FLOWSPAN_TELEMETRY_EMIT("headless_frame", [&] {
      const std::chrono::duration<double, std::milli> frame_ms =
          telemetry_active ? (std::chrono::steady_clock::now() - frame_start)
                           : std::chrono::steady_clock::duration::zero();
      return std::array<sim::telemetry::MetricField, 4>{{
          {"frame", static_cast<std::int64_t>(frame)},
          {"sim_time_s", time_s},
          {"particles",
           static_cast<std::uint64_t>(simulation.particles.size())},
          {"frame_ms", frame_ms.count()},
      }};
    });
  }
  const auto end = std::chrono::steady_clock::now();
  const std::chrono::duration<double, std::milli> elapsed = end - start;
  const auto steps =
      static_cast<long long>(total_frames) * domain.substeps_per_window;
  FLOWSPAN_LOG_INFO("completed {} steps ({:.3f} ms/step)", steps,
                    elapsed.count() / steps);
  std::cout << simulation.particles.size() << " particles, " << steps
            << " steps, " << omp_get_max_threads() << " max threads, "
            << elapsed.count() / steps << " ms/step\n";
}
