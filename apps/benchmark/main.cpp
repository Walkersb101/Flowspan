#include <omp.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <string>
#include <vector>

#include "coupling/wind_water.hpp"
#include "flip/simulation.hpp"
#include "lbm/solver.hpp"

namespace {

using Clock = std::chrono::steady_clock;

struct BenchStats {
  double median_ms = 0.0;
  double min_ms = 0.0;
  double max_ms = 0.0;
};

template <typename Fn>
BenchStats measure_steps(int warmup, int steps, Fn &&fn) {
  for (int i = 0; i < warmup; ++i) fn();
  std::vector<double> times;
  times.reserve(steps);
  for (int i = 0; i < steps; ++i) {
    const auto t0 = Clock::now();
    fn();
    const auto t1 = Clock::now();
    times.push_back(std::chrono::duration<double, std::milli>(t1 - t0).count());
  }
  std::sort(times.begin(), times.end());
  return {times[times.size() / 2], times.front(), times.back()};
}

void print_row(const std::string &name, const BenchStats &s,
               const std::string &extra) {
  std::cout << std::left << std::setw(34) << name << std::right << std::fixed
            << std::setprecision(3) << std::setw(9) << s.median_ms
            << std::setw(9) << s.min_ms << std::setw(9) << s.max_ms << "   "
            << extra << '\n';
}

}  // namespace

int main() {
  std::cout << "Flowspan Benchmark (threads=" << omp_get_max_threads() << ")\n";
  std::cout << std::left << std::setw(34) << "Workload" << std::right
            << std::setw(9) << "Med(ms)" << std::setw(9) << "Min(ms)"
            << std::setw(9) << "Max(ms)" << "   Accuracy / Throughput\n";
  std::cout << std::string(86, '-') << '\n';

  // 1. Single FLIP (32^3, 32768 particles)
  {
    flip::Simulation sim(32);
    sim.transfer_mode = flip::TransferMode::flip;
    sim.vorticity_confinement = 0.0f;
    const auto s = measure_steps(3, 25, [&] { sim.step(1.0f / 120.0f); });
    const auto d = sim.diagnostics();
    std::ostringstream oss;
    oss << std::scientific << std::setprecision(2)
        << "div=" << d.max_abs_divergence << " max_u=" << std::fixed
        << std::setprecision(2) << d.max_speed;
    print_row("FLIP 32^3 (32k pts)", s, oss.str());
  }

  // 2. Single APIC (32^3, 32768 particles)
  {
    flip::Simulation sim(32);
    sim.transfer_mode = flip::TransferMode::apic;
    sim.vorticity_confinement = 0.0f;
    const auto s = measure_steps(3, 25, [&] { sim.step(1.0f / 120.0f); });
    const auto d = sim.diagnostics();
    std::ostringstream oss;
    oss << std::scientific << std::setprecision(2)
        << "div=" << d.max_abs_divergence << " max_u=" << std::fixed
        << std::setprecision(2) << d.max_speed;
    print_row("APIC 32^3 (32k pts)", s, oss.str());
  }

  // 3. APIC + Vorticity Confinement (32^3, 32768 particles)
  {
    flip::Simulation sim(32);
    sim.transfer_mode = flip::TransferMode::apic;
    sim.vorticity_confinement = 4.0f;
    const auto s = measure_steps(3, 25, [&] { sim.step(1.0f / 120.0f); });
    const auto d = sim.diagnostics();
    std::ostringstream oss;
    oss << std::scientific << std::setprecision(2)
        << "div=" << d.max_abs_divergence << " max_u=" << std::fixed
        << std::setprecision(2) << d.max_speed;
    print_row("APIC + Vorticity 32^3 (32k pts)", s, oss.str());
  }

  // 4. LBM D3Q19 TRT + Smagorinsky LES (48x32x32 = 49,152 cells)
  {
    constexpr int nx = 48, ny = 32, nz = 32;
    constexpr double dx = 0.05;
    lbm::LbmUnits units{dx, 0.002, 1.225, 0.0015, 0.15};
    lbm::LbmSolver solver(sim::Lattice3D(nx, ny, nz, float(dx)), units);
    for (int k = 0; k < nz; ++k)
      for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
          if (j == 0 || j == ny - 1 || k == 0 || k == nz - 1)
            solver.set_solid(i, j, k);
    const auto s = measure_steps(5, 40, [&] { solver.step({1.0, 0.0, 0.0}); });
    const auto d = solver.diagnostics();
    const double mlups = (double(nx) * ny * nz) / (s.median_ms * 1e-3) / 1e6;
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(1) << mlups
        << " MLUPS | Ma=" << std::setprecision(3)
        << (d.max_speed_lb * std::sqrt(3.0));
    print_row("LBM TRT+LES 48x32x32 (49k cells)", s, oss.str());
  }

  // 5. Coupled Adaptive Waterfall (24x24x16 + 2:1 nested LBM + APIC + Vort)
  {
    constexpr float h = 0.0416667f;
    const sim::Lattice3D main_cube(24, 24, 16, h);
    const flip::ChimeraDomainSpec outlet_pipe{
        sim::Lattice3D(12, 8, 8, h),
        sim::RigidTransform3D::rotation_z(-std::numbers::pi_v<float> / 12.0f,
                                          {0.95f, 0.02f, 0.1667f}),
        1,
    };
    const sim::ParticleSource source{{0.18f, 0.86f, 0.18f},
                                     {0.12f, 0.08f, 0.28f},
                                     {4, 3, 6},
                                     {0, -0.6f, 0},
                                     15000};
    const sim::ParticleSink sink{{0.35f, 0.0f, 0.0f}, {0.15f, 0.34f, 0.34f}};
    coupling::WindWaterOptions opts;
    opts.lbm_substeps = 3;
    opts.wind_accel_ms2 = {3.2, 0.0, 0.0};
    opts.drag_coefficient = 1.8f;
    opts.air_kinematic_viscosity_m2_s = 0.0015;
    opts.funnel_left_height_m = 0.28f;
    coupling::WindWaterfallSimulation sim(main_cube, outlet_pipe, source, sink,
                                          0.007f, opts);
    for (std::size_t d = 0; d < sim.chimera().domain_count(); ++d) {
      auto &dom = sim.chimera().domain(static_cast<int>(d));
      dom.transfer_mode = flip::TransferMode::apic;
      dom.vorticity_confinement = 4.0f;
    }
    sim.add_air_refinement_region({0.25f, 0.06f, 0.14f}, {0.90f, 0.46f, 0.52f},
                                  2, 1);
    const auto s = measure_steps(10, 20, [&] { sim.step(); });
    const auto d = sim.diagnostics();
    std::ostringstream oss;
    oss << d.water_particles << " pts | div=" << std::scientific
        << std::setprecision(1) << d.max_water_divergence;
    print_row("Waterfall 24x24x16 + 2:1 LBM", s, oss.str());
  }

  return 0;
}
