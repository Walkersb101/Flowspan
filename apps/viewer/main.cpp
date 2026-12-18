#include <imgui.h>
#include <omp.h>
#include <raylib.h>
#include <rlImGui.h>
#include <rlgl.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <memory>
#include <numbers>
#include <ranges>

#include "coupling/wind_water.hpp"
#include "flip/chimera.hpp"
#include "flip/simulation.hpp"
#include "lbm/solver.hpp"

namespace {
void draw_particles(const flip::Particles &p, float radius,
                    Color color = {75, 190, 245, 255}) {
  rlBegin(RL_LINES);
  rlColor4ub(color.r, color.g, color.b, color.a);
  for (auto [x, y, z] : p.positions()) {
    rlVertex3f(x - radius, y, z);
    rlVertex3f(x + radius, y, z);
    rlVertex3f(x, y - radius, z);
    rlVertex3f(x, y + radius, z);
    rlVertex3f(x, y, z - radius);
    rlVertex3f(x, y, z + radius);
  }
  rlEnd();
}

void draw_transformed_particles(const flip::Particles &p,
                                const sim::RigidTransform3D &transform,
                                float radius, Color color) {
  rlBegin(RL_LINES);
  rlColor4ub(color.r, color.g, color.b, color.a);
  for (auto [lx, ly, lz] : p.positions()) {
    const auto [x, y, z] = transform.point_to_world({lx, ly, lz});
    rlVertex3f(x - radius, y, z);
    rlVertex3f(x + radius, y, z);
    rlVertex3f(x, y - radius, z);
    rlVertex3f(x, y + radius, z);
    rlVertex3f(x, y, z - radius);
    rlVertex3f(x, y, z + radius);
  }
  rlEnd();
}

void draw_transformed_box(std::array<float, 3> origin,
                          std::array<float, 3> size,
                          const sim::RigidTransform3D &transform, Color color) {
  const float lx = size[0];
  const float ly = size[1];
  const float lz = size[2];
  const auto c = [&](float x, float y, float z) -> Vector3 {
    const auto w =
        transform.point_to_world({origin[0] + x, origin[1] + y, origin[2] + z});
    return {w[0], w[1], w[2]};
  };
  const Vector3 p000 = c(0, 0, 0), p100 = c(lx, 0, 0), p110 = c(lx, ly, 0),
                p010 = c(0, ly, 0);
  const Vector3 p001 = c(0, 0, lz), p101 = c(lx, 0, lz), p111 = c(lx, ly, lz),
                p011 = c(0, ly, lz);
  DrawLine3D(p000, p100, color);
  DrawLine3D(p100, p110, color);
  DrawLine3D(p110, p010, color);
  DrawLine3D(p010, p000, color);
  DrawLine3D(p001, p101, color);
  DrawLine3D(p101, p111, color);
  DrawLine3D(p111, p011, color);
  DrawLine3D(p011, p001, color);
  DrawLine3D(p000, p001, color);
  DrawLine3D(p100, p101, color);
  DrawLine3D(p110, p111, color);
  DrawLine3D(p010, p011, color);
}

void draw_transformed_box(const sim::Lattice3D &lat,
                          const sim::RigidTransform3D &transform, Color color) {
  draw_transformed_box(
      lat.origin,
      {lat.nx * lat.spacing, lat.ny * lat.spacing, lat.nz * lat.spacing},
      transform, color);
}

std::unique_ptr<flip::ChimeraSimulation> make_chimera_scene(bool half_pipe) {
  constexpr float h = 0.05f;
  const float angle = std::numbers::pi_v<float> / 4.0f;
  if (half_pipe) {
    auto sim = std::make_unique<flip::ChimeraSimulation>(
        std::vector<flip::ChimeraDomainSpec>{
            {sim::Lattice3D(24, 12, 8, h), sim::RigidTransform3D::identity(),
             2},
            {sim::Lattice3D(8, 22, 8, h),
             sim::RigidTransform3D::rotation_z(-angle, {0.90f, 0.29f, 0.0f}),
             1},
            {sim::Lattice3D(8, 22, 8, h),
             sim::RigidTransform3D::rotation_z(angle, {0.0f, 0.0f, 0.0f}), 1},
        });
    sim->seed_local_block(1, {0.06f, 0.35f, 0.05f}, {0.28f, 0.60f, 0.30f},
                          {10, 20, 10});
    return sim;
  }
  flip::ChimeraDomainSpec bottom{
      sim::Lattice3D(32, 16, 8, h),
      sim::RigidTransform3D::identity(),
      2,
  };
  flip::ChimeraDomainSpec top{
      sim::Lattice3D(8, 24, 8, h),
      sim::RigidTransform3D::rotation_z(-angle, {1.25f, 0.29f, 0.0f}),
      1,
  };
  auto sim = std::make_unique<flip::ChimeraSimulation>(bottom, top);
  // Seed a slug of water high up on the 45-degree ramp so it slides down into
  // the horizontal tank, bounces off the far wall, and sloshes back up.
  sim->seed_local_block(1, {0.06f, 0.40f, 0.05f}, {0.28f, 0.65f, 0.30f},
                        {10, 22, 10});
  return sim;
}
std::unique_ptr<lbm::LbmSolver> make_lbm_wind_tunnel() {
  constexpr int nx = 32, ny = 12, nz = 12;
  constexpr double dx = 0.05;
  constexpr double dt = 0.002;
  constexpr double nu = 0.015;
  const lbm::LbmUnits units{dx, dt, 1.225, nu};
  auto solver = std::make_unique<lbm::LbmSolver>(
      sim::Lattice3D(nx, ny, nz, static_cast<float>(dx)), units);
  for (int k = 0; k < nz; ++k) {
    for (int j = 0; j < ny; ++j) {
      for (int i = 0; i < nx; ++i) {
        if (j == 0 || j == ny - 1 || k == 0 || k == nz - 1)
          solver->set_solid(i, j, k);
        // Central bluff-body obstacle in the wind tunnel.
        if (i >= 8 && i <= 11 && j >= 4 && j <= 7 && k >= 4 && k <= 7)
          solver->set_solid(i, j, k);
      }
    }
  }
  return solver;
}

void draw_lbm_field(const lbm::LbmSolver &solver, bool draw_obstacle,
                    Color box_color = {100, 145, 185, 255}, int stride = 2) {
  const auto &lat = solver.lattice();
  const float h = lat.spacing;
  const float lx = lat.nx * h, ly = lat.ny * h, lz = lat.nz * h;
  DrawCubeWires({lat.origin[0] + lx * 0.5f, lat.origin[1] + ly * 0.5f,
                 lat.origin[2] + lz * 0.5f},
                lx, ly, lz, box_color);
  if (draw_obstacle) {
    DrawCubeWires({lat.origin[0] + 10.0f * h, lat.origin[1] + 6.0f * h,
                   lat.origin[2] + 6.0f * h},
                  4.0f * h, 4.0f * h, 4.0f * h, ORANGE);
  }

  const auto diag = solver.diagnostics();
  const float v_scale =
      diag.max_speed_ms > 1e-4 ? float(1.5 * h / diag.max_speed_ms) : 0.0f;
  rlBegin(RL_LINES);
  for (int k = 1; k < lat.nz - 1; k += stride) {
    for (int j = 1; j < lat.ny - 1; ++j) {
      for (int i = 0; i < lat.nx; ++i) {
        if (solver.cell_state(i, j, k) == lbm::CellState::solid) continue;
        const auto v = solver.velocity_ms(i, j, k);
        const float speed = static_cast<float>(
            std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]));
        const float t =
            diag.max_speed_ms > 1e-6
                ? std::clamp(speed / float(diag.max_speed_ms), 0.0f, 1.0f)
                : 0.0f;
        const auto r = static_cast<unsigned char>(40 + 215 * t);
        const auto g =
            static_cast<unsigned char>(180 + 50 * (1.0f - std::abs(2 * t - 1)));
        const auto b = static_cast<unsigned char>(245 * (1.0f - t));
        rlColor4ub(r, g, b, 255);
        const float x = lat.origin[0] + (i + 0.5f) * h;
        const float y = lat.origin[1] + (j + 0.5f) * h;
        const float z = lat.origin[2] + (k + 0.5f) * h;
        rlVertex3f(x, y, z);
        rlVertex3f(x + float(v[0]) * v_scale, y + float(v[1]) * v_scale,
                   z + float(v[2]) * v_scale);
      }
    }
  }
  rlEnd();
}

std::unique_ptr<coupling::WindWaterfallSimulation> make_wind_water_scene() {
  constexpr float h = 0.0416667f;
  constexpr float outlet_pipe_tilt_rad = -std::numbers::pi_v<float> / 12.0f;
  constexpr float funnel_left_height_m = 0.28f;
  const sim::Lattice3D main_cube(24, 24, 16, h);  // 1.0 x 1.0 x 0.667 m
  const flip::ChimeraDomainSpec outlet_pipe{
      sim::Lattice3D(12, 8, 8, h),
      sim::RigidTransform3D::rotation_z(outlet_pipe_tilt_rad,
                                        {0.95f, 0.02f, 0.1667f}),
      1,
  };
  const sim::ParticleSource source{
      {0.18f, 0.86f, 0.18f},
      {0.12f, 0.08f, 0.28f},
      {4, 3, 6},
      {0.0f, -0.6f, 0.0f},
      20000,
  };
  const sim::ParticleSink sink{{0.35f, 0.0f, 0.0f}, {0.15f, 0.34f, 0.34f}};
  coupling::WindWaterOptions opts;
  opts.lbm_substeps = 4;
  opts.air_kinematic_viscosity_m2_s = 0.01;
  opts.wind_accel_ms2 = {1.8, 0.0, 0.0};
  opts.drag_coefficient = 2.2f;
  opts.funnel_left_height_m = funnel_left_height_m;
  auto sim = std::make_unique<coupling::WindWaterfallSimulation>(
      main_cube, outlet_pipe, source, sink, 0.007f, opts);
  for (std::size_t d = 0; d < sim->chimera().domain_count(); ++d) {
    auto &dom = sim->chimera().domain(static_cast<int>(d));
    dom.transfer_mode = flip::TransferMode::apic;
    dom.vorticity_confinement = 4.0f;
  }
  // Adaptive 2:1 nested LBM patch around the waterfall splash zone & funnel
  // bottom (48x48x32 effective air resolution where water impacts and exits).
  sim->add_air_refinement_region({0.25f, 0.06f, 0.14f}, {0.90f, 0.46f, 0.52f},
                                 2, 1);
  return sim;
}

}  // namespace

int main(int argc, char **argv) {
  bool smoke = false;
  int scene_mode = 0;
  int capture_steps = 0;
  const char *capture_path = nullptr;
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--smoke") == 0)
      smoke = true;
    else if (std::strcmp(argv[i], "--chimera") == 0)
      scene_mode = 1;
    else if (std::strcmp(argv[i], "--lbm") == 0)
      scene_mode = 3;
    else if (std::strcmp(argv[i], "--wind") == 0)
      scene_mode = 4;
    else if (std::strcmp(argv[i], "--capture") == 0 && i + 2 < argc) {
      capture_steps = std::atoi(argv[++i]);
      capture_path = argv[++i];
    }
  }
  auto chimera_mode = [&] { return scene_mode == 1 || scene_mode == 2; };
  auto lbm_mode = [&] { return scene_mode == 3; };
  auto wind_mode = [&] { return scene_mode == 4; };
  SetConfigFlags(FLAG_WINDOW_RESIZABLE | FLAG_MSAA_4X_HINT);
  InitWindow(1280, 800, "Flowspan | CPU simulation sandbox");
  if (!IsWindowReady()) return 1;
  SetTargetFPS(60);
  rlImGuiSetup(true);
  ImGui::GetIO().IniFilename = nullptr;
  flip::Simulation simulation;
  auto chimera = chimera_mode() ? make_chimera_scene(scene_mode == 2) : nullptr;
  auto lbm_solver = lbm_mode() ? make_lbm_wind_tunnel() : nullptr;
  auto wind_water = wind_mode() ? make_wind_water_scene() : nullptr;
  float base_wind_x =
      wind_water ? static_cast<float>(wind_water->options().wind_accel_ms2[0])
                 : 1.8f;
  bool wind_gust = false;
  std::string last_error;
  if (wind_mode()) {
    simulation.transfer_mode = flip::TransferMode::apic;
    simulation.vorticity_confinement = 3.0f;
  }
  flip::ChimeraWindowStats chimera_stats;
  auto draft = simulation.scenario();
  bool preview = false;
  Camera3D camera{{2, 1.5f, 2},
                  chimera_mode() ? Vector3{1.1f, 0.45f, 0.2f}
                  : lbm_mode()   ? Vector3{0.8f, 0.3f, 0.3f}
                  : wind_mode()  ? Vector3{0.6f, 0.3f, 0.25f}
                                 : Vector3{0.5f, 0.5f, 0.5f},
                  {0, 1, 0},
                  45,
                  CAMERA_PERSPECTIVE};
  float yaw = chimera_mode() || lbm_mode() || wind_mode() ? 0.25f : 0.8f;
  float pitch = chimera_mode() || lbm_mode() || wind_mode() ? 0.22f : 0.4f;
  float distance = chimera_mode()                ? 3.2f
                   : (lbm_mode() || wind_mode()) ? 2.4f
                                                 : 2.5f;
  float dt = chimera_mode() ? 0.01f
             : lbm_mode()   ? 0.002f
             : wind_mode()  ? 0.006f
                            : 1.0f / 120.0f;
  double accumulator = 0.0, simulation_time = 0.0, step_ms = 0.0;
  bool paused = !smoke && !capture_path, show_grid = true;
  bool show_demo = false;
  float particle_radius = chimera_mode() ? 0.01f : 0.004f;
  int threads = omp_get_max_threads();
  int frames = 0;
  int result = 0;

  while (!WindowShouldClose()) {
    BeginDrawing();
    ClearBackground({18, 23, 33, 255});
    rlImGuiBegin();
    const auto &io = ImGui::GetIO();
    bool toggle_play = !io.WantCaptureKeyboard && IsKeyPressed(KEY_SPACE);
    bool reset = !io.WantCaptureKeyboard && IsKeyPressed(KEY_R);
    bool single_step = paused && !io.WantCaptureKeyboard && IsKeyPressed(KEY_N);
    if (!io.WantCaptureKeyboard && IsKeyPressed(KEY_G)) show_grid = !show_grid;

    preview = false;
    ImGui::SetNextWindowPos({16, 16}, ImGuiCond_FirstUseEver);
    ImGui::SetNextWindowSize({340, 0}, ImGuiCond_FirstUseEver);
    if (ImGui::Begin("Simulation", nullptr,
                     ImGuiWindowFlags_AlwaysAutoResize)) {
      const char *modes[] = {"Single FLIP (32^3)", "Chimera 45 deg Ramp (2:1)",
                             "Chimera 3-Domain Half-Pipe",
                             "LBM Air Wind Tunnel (D3Q19)",
                             "Wind over Water (LBM + FLIP)"};
      if (ImGui::Combo("Mode", &scene_mode, modes, 5)) {
        paused = true;
        simulation_time = accumulator = step_ms = 0;
        if (chimera_mode()) {
          chimera = make_chimera_scene(scene_mode == 2);
          chimera_stats = {};
          camera.target = scene_mode == 2 ? Vector3{0.6f, 0.45f, 0.2f}
                                          : Vector3{1.1f, 0.45f, 0.2f};
          yaw = 0.25f;
          pitch = 0.22f;
          distance = 3.2f;
          dt = 0.01f;
          particle_radius = 0.01f;
        } else if (lbm_mode()) {
          lbm_solver = make_lbm_wind_tunnel();
          camera.target = {0.8f, 0.3f, 0.3f};
          yaw = 0.25f;
          pitch = 0.22f;
          distance = 2.4f;
          dt = 0.002f;
        } else if (wind_mode()) {
          wind_water = make_wind_water_scene();
          base_wind_x =
              static_cast<float>(wind_water->options().wind_accel_ms2[0]);
          camera.target = {0.6f, 0.3f, 0.25f};
          yaw = 0.25f;
          pitch = 0.22f;
          distance = 2.4f;
          dt = 0.008f;
          particle_radius = 0.01f;
        } else {
          simulation.reset();
          camera.target = {0.5f, 0.5f, 0.5f};
          yaw = 0.8f;
          pitch = 0.4f;
          distance = 2.5f;
          dt = 1.0f / 120.0f;
          particle_radius = 0.004f;
        }
      }
      ImGui::Text("%s | %zu %s", paused ? "Paused" : "Running",
                  chimera_mode() ? chimera->total_particles()
                  : lbm_mode()   ? lbm_solver->diagnostics().fluid_cells
                  : wind_mode()  ? wind_water->chimera().total_particles()
                                 : simulation.particles.size(),
                  lbm_mode() ? "fluid cells" : "particles");
      ImGui::Text("t = %.2f s | %.3f ms/step", simulation_time, step_ms);
      if (ImGui::Button(paused ? "Play" : "Pause")) toggle_play = true;
      ImGui::SameLine();
      ImGui::BeginDisabled(!paused);
      if (ImGui::Button("Step")) single_step = true;
      ImGui::EndDisabled();
      ImGui::SameLine();
      if (ImGui::Button("Reset")) reset = true;
      ImGui::Separator();
      if (!chimera_mode() && !lbm_mode() && !wind_mode()) {
        preview = ImGui::CollapsingHeader("Scenario editor");
        if (preview) {
          ImGui::TextUnformatted("Block coordinates (X, Y, Z)");
          constexpr auto clamp = ImGuiSliderFlags_AlwaysClamp;
          ImGui::SliderFloat3("Origin", draft.origin.data(), 0, 0.99f, "%.2f",
                              clamp);
          ImGui::SliderFloat3("Size", draft.size.data(), 0.01f, 1, "%.2f",
                              clamp);
          ImGui::SliderFloat3("Velocity", draft.velocity.data(), -5, 5, "%.2f",
                              clamp);
          ImGui::SliderInt3("Samples", draft.samples.data(), 1,
                            flip::Scenario::max_samples, "%d", clamp);
          bool fits = true;
          for (int axis = 0; axis < 3; ++axis)
            fits &= draft.origin[axis] + draft.size[axis] <= 1;
          ImGui::Text("%d particles", draft.count());
          if (!fits)
            ImGui::TextColored({1, 0.6f, 0.3f, 1},
                               "Block extends outside the box");
          ImGui::BeginDisabled(!fits);
          if (ImGui::Button("Apply and pause")) {
            simulation.reset(draft);
            paused = true;
            toggle_play = single_step = reset = false;
            simulation_time = accumulator = step_ms = 0;
          }
          ImGui::EndDisabled();
          ImGui::SameLine();
          if (ImGui::Button("Revert")) draft = simulation.scenario();
          ImGui::SameLine();
          if (ImGui::Button("Defaults")) draft = {};
          ImGui::Separator();
        }
      }
      if (ImGui::SliderInt("CPU threads", &threads, 1, omp_get_num_procs()))
        omp_set_num_threads(threads);
      if (ImGui::SliderFloat("Time step (s)", &dt, 1.0f / 240, 1.0f / 30,
                             "%.5f"))
        accumulator = 0;
      ImGui::SliderFloat("FLIP ratio", &simulation.flip_ratio, 0, 1, "%.2f",
                         ImGuiSliderFlags_AlwaysClamp);
      bool use_apic = simulation.transfer_mode == flip::TransferMode::apic;
      if (ImGui::Checkbox("APIC transfer", &use_apic)) {
        const auto mode =
            use_apic ? flip::TransferMode::apic : flip::TransferMode::flip;
        simulation.transfer_mode = mode;
        if (chimera) {
          for (std::size_t d = 0; d < chimera->domain_count(); ++d)
            chimera->domain(static_cast<int>(d)).transfer_mode = mode;
        }
        if (wind_water) {
          for (std::size_t d = 0; d < wind_water->chimera().domain_count(); ++d)
            wind_water->chimera().domain(static_cast<int>(d)).transfer_mode =
                mode;
        }
      }
      if (ImGui::SliderFloat("Vorticity", &simulation.vorticity_confinement,
                             0.0f, 10.0f, "%.1f")) {
        if (chimera) {
          for (std::size_t d = 0; d < chimera->domain_count(); ++d)
            chimera->domain(static_cast<int>(d)).vorticity_confinement =
                simulation.vorticity_confinement;
        }
        if (wind_water) {
          for (std::size_t d = 0; d < wind_water->chimera().domain_count(); ++d)
            wind_water->chimera()
                .domain(static_cast<int>(d))
                .vorticity_confinement = simulation.vorticity_confinement;
        }
      }
      ImGui::Checkbox("Floor grid", &show_grid);
      ImGui::SliderFloat("Particle size", &particle_radius, 0.001f, 0.012f,
                         "%.3f");
      ImGui::Checkbox("ImGui widget examples", &show_demo);
      if (ImGui::CollapsingHeader("Diagnostics",
                                  ImGuiTreeNodeFlags_DefaultOpen)) {
        if (chimera_mode()) {
          ImGui::Text("Domains: %zu", chimera->domain_count());
          for (std::size_t d = 0; d < chimera->domain_count(); ++d) {
            const float div = d < chimera_stats.max_abs_divergence.size()
                                  ? chimera_stats.max_abs_divergence[d]
                                  : 0.0f;
            ImGui::Text("  D%zu (%dx): %zu pts | div=%.1e", d,
                        chimera->spec(static_cast<int>(d)).substeps_per_window,
                        chimera->domain(static_cast<int>(d)).particles.size(),
                        div);
          }
          ImGui::Text("Schwarz iters: %d (%s)", chimera_stats.iterations,
                      chimera_stats.converged ? "conv" : "max");
          ImGui::Text("Fringe dU: %.2e | dP: %.2e",
                      chimera_stats.max_fringe_velocity_change,
                      chimera_stats.max_fringe_pressure_jump);
        } else if (lbm_mode()) {
          const auto d = lbm_solver->diagnostics();
          ImGui::Text("Max air speed: %.3f m/s (Ma=%.3f)", d.max_speed_ms,
                      d.max_speed_lb * std::sqrt(lbm::inv_cs_squared));
          ImGui::Text("Total mass (lb): %.2f", d.total_mass_lb);
          ImGui::Text("KE (lb): %.4e", d.kinetic_energy_lb);
        } else if (wind_mode()) {
          ImGui::SliderFloat("Wind X (m/s^2)", &base_wind_x, -12.0f, 12.0f,
                             "%.1f");
          ImGui::Checkbox("Wind gust", &wind_gust);
          ImGui::SliderFloat("Air drag",
                             &wind_water->options().drag_coefficient, 0.0f,
                             2.5f, "%.2f");
          const auto d = wind_water->diagnostics();
          const auto stab = wind_water->stability();
          const ImVec4 stab_color =
              stab.level == sim::sync::StabilityLevel::ok
                  ? ImVec4{0.35f, 0.90f, 0.45f, 1.0f}
              : stab.level == sim::sync::StabilityLevel::warning
                  ? ImVec4{1.0f, 0.78f, 0.25f, 1.0f}
                  : ImVec4{1.0f, 0.35f, 0.35f, 1.0f};
          ImGui::TextColored(stab_color, "Status: %s", stab.message.c_str());
          ImGui::Text("CFL: %.2f | Substeps: FLIP %d/%d, LBM %d", stab.flip_cfl,
                      stab.flip_substeps, stab.flip_max_substeps,
                      stab.lbm_substeps);
          ImGui::Text("Effective wind X: %.1f m/s^2",
                      wind_water->options().wind_accel_ms2[0]);
          ImGui::Text("Water max speed: %.3f m/s | div=%.1e",
                      d.max_water_speed_ms, d.max_water_divergence);
          ImGui::Text("Air max speed: %.3f m/s (Ma=%.3f)", d.max_air_speed_ms,
                      d.max_air_mach);
          ImGui::Text("Emitted: %zu | Drained: %zu",
                      wind_water->total_emitted(), wind_water->total_drained());
          if (!last_error.empty()) {
            ImGui::TextColored({1.0f, 0.35f, 0.35f, 1.0f}, "Error: %s",
                               last_error.c_str());
          }
        } else {
          const auto diagnostics = simulation.diagnostics();
          ImGui::Text("Max particle speed: %.4f units/s",
                      diagnostics.max_speed);
          ImGui::Text("Fluid max |div|: %.4f /s",
                      diagnostics.max_abs_divergence);
          ImGui::Text("Particle to grid: %.3f ms",
                      simulation.timings.particle_to_grid_ms);
          ImGui::Text("Gravity: %.3f ms", simulation.timings.gravity_ms);
          ImGui::Text("Projection: %.3f ms", simulation.timings.projection_ms);
          ImGui::Text("Grid to particle: %.3f ms",
                      simulation.timings.grid_to_particle_ms);
          ImGui::Text("Advection: %.3f ms", simulation.timings.advection_ms);
          ImGui::Text("Collisions: %.3f ms", simulation.timings.collisions_ms);
        }
      }
      ImGui::Separator();
      ImGui::TextUnformatted("Space: play/pause | N: step | R: reset");
      ImGui::TextUnformatted("Right drag: orbit | Wheel: zoom");
    }
    ImGui::End();
    if (show_demo) ImGui::ShowDemoWindow(&show_demo);

    if (toggle_play) {
      paused = !paused;
      accumulator = 0;
      single_step = false;
    }
    if (reset) {
      if (chimera_mode()) {
        chimera = make_chimera_scene(scene_mode == 2);
        chimera_stats = {};
      } else if (lbm_mode()) {
        lbm_solver = make_lbm_wind_tunnel();
      } else if (wind_mode()) {
        wind_water = make_wind_water_scene();
        base_wind_x =
            static_cast<float>(wind_water->options().wind_accel_ms2[0]);
      } else {
        simulation.reset();
      }
      simulation_time = 0;
      accumulator = 0;
      step_ms = 0;
      last_error.clear();
    }
    if (!io.WantCaptureMouse && IsMouseButtonDown(MOUSE_BUTTON_RIGHT)) {
      const auto delta = GetMouseDelta();
      yaw -= delta.x * 0.006f;
      pitch = std::clamp(pitch + delta.y * 0.006f, -1.4f, 1.4f);
    }
    if (!io.WantCaptureMouse)
      distance = std::clamp(distance - GetMouseWheelMove() * 0.15f, 0.8f, 6.0f);
    camera.position = {
        camera.target.x + distance * std::cos(pitch) * std::sin(yaw),
        camera.target.y + distance * std::sin(pitch),
        camera.target.z + distance * std::cos(pitch) * std::cos(yaw)};

    if (!paused)
      accumulator += capture_path ? dt : std::min(GetFrameTime(), 0.1f);
    if (single_step) accumulator = dt;
    int substeps = 0;
    const int max_substeps = chimera_mode() || wind_mode() ? 1
                             : lbm_mode()                  ? 4
                                                           : 8;
    while (accumulator >= dt && substeps < max_substeps) {
      const double start = GetTime();
      try {
        if (chimera_mode())
          chimera_stats = chimera->step_window(dt);
        else if (lbm_mode())
          lbm_solver->step({0.8, 0.0, 0.0});
        else if (wind_mode()) {
          // Weakly-compressible D3Q19 LBM requires Ma < 0.30; keep full wind
          // and gust authority below kLbmTaperStartMach and taper smoothly to
          // zero by kLbmTaperEndMach so the lattice never goes supersonic.
          constexpr double kLbmTaperStartMach = 0.18;
          constexpr double kLbmTaperEndMach = 0.25;
          constexpr double kGustPeakBonusMs2 = 6.0;
          constexpr double kGustPeriodS = 1.6;
          constexpr double kGustDutyExponent = 6.0;
          constexpr double kTwoPi = 6.283185307179586;
          const double air_mach = wind_water->diagnostics().max_air_mach;
          const double mach_headroom =
              std::clamp((kLbmTaperEndMach - air_mach) /
                             (kLbmTaperEndMach - kLbmTaperStartMach),
                         0.0, 1.0);
          const double gust_env =
              wind_gust
                  ? std::pow(0.5 * (1.0 + std::sin(kTwoPi * simulation_time /
                                                   kGustPeriodS)),
                             kGustDutyExponent)
                  : 0.0;
          const double wind_dir = base_wind_x >= 0.0f ? 1.0 : -1.0;
          wind_water->options().wind_accel_ms2[0] =
              (double(base_wind_x) + wind_dir * kGustPeakBonusMs2 * gust_env) *
              mach_headroom;
          // Gentle 3D eddy perturbation in y/z to seed Kelvin-Helmholtz eddies.
          const double eddy_scale = (1.0 + gust_env) * mach_headroom;
          wind_water->options().wind_accel_ms2[1] =
              0.4 * eddy_scale * std::sin(simulation_time * 5.0);
          wind_water->options().wind_accel_ms2[2] =
              0.7 * eddy_scale * std::cos(simulation_time * 3.7);
          const double actual_dt = wind_water->step(dt);
          simulation_time += static_cast<float>(actual_dt) - dt;
        } else
          simulation.step(dt);
      } catch (const std::exception &e) {
        last_error = e.what();
        paused = true;
        accumulator = 0;
        break;
      }
      step_ms = (GetTime() - start) * 1000;
      simulation_time += dt;
      accumulator -= dt;
      ++substeps;
    }
    // shortcut: discard excess wall time under load; use offline stepping for
    // exact duration.
    if (substeps == max_substeps) accumulator = 0;

    BeginMode3D(camera);
    if (show_grid) {
      for (int i : std::views::iota(0, 11)) {
        const float t = i / 10.0f;
        DrawLine3D({t, 0, 0}, {t, 0, 1}, {45, 55, 70, 255});
        DrawLine3D({0, 0, t}, {1, 0, t}, {45, 55, 70, 255});
      }
    }
    if (chimera_mode()) {
      constexpr std::array<Color, 4> box_colors{
          Color{100, 145, 185, 255},
          Color{240, 165, 70, 255},
          Color{85, 200, 130, 255},
          Color{195, 120, 235, 255},
      };
      constexpr std::array<Color, 4> pt_colors{
          Color{75, 190, 245, 255},
          Color{255, 165, 65, 255},
          Color{95, 230, 145, 255},
          Color{215, 140, 255, 255},
      };
      for (std::size_t d = 0; d < chimera->domain_count(); ++d) {
        const int idx = static_cast<int>(d);
        draw_transformed_box(chimera->spec(idx).lattice,
                             chimera->spec(idx).transform,
                             box_colors[d % box_colors.size()]);
        draw_transformed_particles(
            chimera->domain(idx).particles, chimera->spec(idx).transform,
            particle_radius, pt_colors[d % pt_colors.size()]);
      }
    } else if (lbm_mode()) {
      draw_lbm_field(*lbm_solver, true);
    } else if (wind_mode()) {
      draw_lbm_field(wind_water->air(), false);
      for (int lvl = 1; lvl < wind_water->nested_air().level_count(); ++lvl) {
        draw_lbm_field(wind_water->nested_air().level(lvl), false,
                       Color{230, 110, 245, 255}, 3);
      }
      const float funnel_h = wind_water->options().funnel_left_height_m;
      if (funnel_h > 0.0f) {
        const auto &lat = wind_water->air().lattice();
        const float lx = lat.nx * lat.spacing;
        const float lz = lat.nz * lat.spacing;
        constexpr Color funnel_color{180, 195, 215, 255};
        DrawLine3D({0.0f, funnel_h, 0.0f}, {lx, 0.0f, 0.0f}, funnel_color);
        DrawLine3D({0.0f, funnel_h, lz}, {lx, 0.0f, lz}, funnel_color);
        DrawLine3D({0.0f, funnel_h, 0.0f}, {0.0f, funnel_h, lz}, funnel_color);
        DrawLine3D({lx, 0.0f, 0.0f}, {lx, 0.0f, lz}, funnel_color);
      }
      const int outlet_idx = wind_water->outlet_domain_index();
      for (int d = 1; d < outlet_idx; ++d) {
        draw_transformed_box(wind_water->chimera().spec(d).lattice,
                             wind_water->chimera().spec(d).transform,
                             Color{0, 225, 255, 255});
      }
      draw_transformed_box(wind_water->chimera().spec(outlet_idx).lattice,
                           wind_water->chimera().spec(outlet_idx).transform,
                           ORANGE);
      constexpr std::array<Color, 3> wind_pt_colors{
          Color{75, 190, 245, 255},
          Color{120, 245, 255, 255},
          Color{95, 230, 145, 255},
      };
      for (std::size_t d = 0; d < wind_water->chimera().domain_count(); ++d) {
        const int idx = static_cast<int>(d);
        const Color col =
            idx == outlet_idx ? wind_pt_colors[2] : wind_pt_colors[d % 2];
        draw_transformed_particles(wind_water->chimera().domain(idx).particles,
                                   wind_water->chimera().spec(idx).transform,
                                   particle_radius, col);
      }
      const auto &src = wind_water->source();
      DrawCubeWires({src.origin[0] + src.size[0] * 0.5f,
                     src.origin[1] + src.size[1] * 0.5f,
                     src.origin[2] + src.size[2] * 0.5f},
                    src.size[0], src.size[1], src.size[2], GREEN);
      const auto &snk = wind_water->sink();
      draw_transformed_box(snk.origin, snk.size,
                           wind_water->chimera().spec(outlet_idx).transform,
                           RED);
    } else {
      DrawCubeWires({0.5f, 0.5f, 0.5f}, 1, 1, 1, {100, 115, 135, 255});
      draw_particles(simulation.particles, particle_radius);
      if (preview) {
        const auto &size = draft.size;
        const auto &origin = draft.origin;
        DrawCubeWires({origin[0] + size[0] / 2, origin[1] + size[1] / 2,
                       origin[2] + size[2] / 2},
                      size[0], size[1], size[2], ORANGE);
      }
    }
    EndMode3D();
    rlImGuiEnd();
    EndDrawing();
    if (smoke && ++frames == 3) {
      const auto *draw_data = ImGui::GetDrawData();
      if (!draw_data || draw_data->TotalVtxCount == 0 || simulation_time <= 0)
        result = 1;
      TakeScreenshot("viewer-smoke.png");
      break;
    }
    if (capture_path && ++frames >= capture_steps) {
      TakeScreenshot(capture_path);
      break;
    }
  }
  rlImGuiShutdown();
  CloseWindow();
  return result;
}
