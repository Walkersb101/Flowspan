#include "flip/simulation.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <imgui.h>
#include <omp.h>
#include <ranges>
#include <raylib.h>
#include <rlImGui.h>
#include <rlgl.h>

namespace {
void draw_particles(const flip::Particles &p, float radius) {
    for (auto i : std::views::iota(std::size_t{0}, p.size())) {
        rlCheckRenderBatchLimit(6);
        rlBegin(RL_LINES);
        rlColor4ub(75, 190, 245, 255);
        rlVertex3f(p.x[i] - radius, p.y[i], p.z[i]);
        rlVertex3f(p.x[i] + radius, p.y[i], p.z[i]);
        rlVertex3f(p.x[i], p.y[i] - radius, p.z[i]);
        rlVertex3f(p.x[i], p.y[i] + radius, p.z[i]);
        rlVertex3f(p.x[i], p.y[i], p.z[i] - radius);
        rlVertex3f(p.x[i], p.y[i], p.z[i] + radius);
        rlEnd();
    }
}
} // namespace

int main(int argc, char **argv) {
    const bool smoke = argc == 2 && std::strcmp(argv[1], "--smoke") == 0;
    SetConfigFlags(FLAG_WINDOW_RESIZABLE | FLAG_MSAA_4X_HINT);
    InitWindow(1280, 800, "FlipFluid | CPU simulation sandbox");
    if (!IsWindowReady()) return 1;
    SetTargetFPS(60);
    rlImGuiSetup(true);
    ImGui::GetIO().IniFilename = nullptr;
    flip::Simulation simulation;
    Camera3D camera{{2, 1.5f, 2}, {0.5f, 0.5f, 0.5f}, {0, 1, 0}, 45, CAMERA_PERSPECTIVE};
    float yaw = 0.8f, pitch = 0.4f, distance = 2.5f;
    float dt = 1.0f / 120.0f;
    double accumulator = 0.0, simulation_time = 0.0, step_ms = 0.0;
    bool paused = !smoke, show_grid = true;
    bool show_demo = false;
    float particle_radius = 0.004f;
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

        ImGui::SetNextWindowPos({16, 16}, ImGuiCond_FirstUseEver);
        ImGui::SetNextWindowSize({340, 0}, ImGuiCond_FirstUseEver);
        if (ImGui::Begin("Simulation", nullptr, ImGuiWindowFlags_AlwaysAutoResize)) {
            ImGui::Text("%s | %zu particles", paused ? "Paused" : "Running",
                        simulation.particles.size());
            ImGui::Text("t = %.2f s | %.3f ms/step", simulation_time, step_ms);
            if (ImGui::Button(paused ? "Play" : "Pause")) toggle_play = true;
            ImGui::SameLine();
            ImGui::BeginDisabled(!paused);
            if (ImGui::Button("Step")) single_step = true;
            ImGui::EndDisabled();
            ImGui::SameLine();
            if (ImGui::Button("Reset")) reset = true;
            ImGui::Separator();
            if (ImGui::SliderInt("CPU threads", &threads, 1, omp_get_num_procs()))
                omp_set_num_threads(threads);
            if (ImGui::SliderFloat("Time step (s)", &dt, 1.0f / 240, 1.0f / 30, "%.5f"))
                accumulator = 0;
            ImGui::Checkbox("Floor grid", &show_grid);
            ImGui::SliderFloat("Particle size", &particle_radius, 0.001f, 0.012f, "%.3f");
            ImGui::Checkbox("ImGui widget examples", &show_demo);
            if (ImGui::CollapsingHeader("Diagnostics", ImGuiTreeNodeFlags_DefaultOpen)) {
                const auto diagnostics = simulation.diagnostics();
                ImGui::Text("Max particle speed: %.4f units/s", diagnostics.max_speed);
                ImGui::Text("Grid max |div|: %.4f /s", diagnostics.max_abs_divergence);
                ImGui::TextDisabled("Demo grid is unused; divergence is initially zero.");
                ImGui::Text("Gravity: %.3f ms", simulation.timings.gravity_ms);
                ImGui::Text("Advection: %.3f ms", simulation.timings.advection_ms);
                ImGui::Text("Collisions: %.3f ms", simulation.timings.collisions_ms);
            }
            ImGui::Separator();
            ImGui::TextUnformatted("Space: play/pause | N: step | R: reset");
            ImGui::TextUnformatted("Right drag: orbit | Wheel: zoom");
            ImGui::TextUnformatted("Demo: gravity + box collisions");
        }
        ImGui::End();
        if (show_demo) ImGui::ShowDemoWindow(&show_demo);

        if (toggle_play) {
            paused = !paused;
            accumulator = 0;
            single_step = false;
        }
        if (reset) {
            simulation.reset();
            simulation_time = 0;
            accumulator = 0;
            step_ms = 0;
        }
        if (!io.WantCaptureMouse && IsMouseButtonDown(MOUSE_BUTTON_RIGHT)) {
            const auto delta = GetMouseDelta();
            yaw -= delta.x * 0.006f;
            pitch = std::clamp(pitch + delta.y * 0.006f, -1.4f, 1.4f);
        }
        if (!io.WantCaptureMouse)
            distance = std::clamp(distance - GetMouseWheelMove() * 0.15f, 0.8f, 6.0f);
        camera.position = {camera.target.x + distance * std::cos(pitch) * std::sin(yaw),
                           camera.target.y + distance * std::sin(pitch),
                           camera.target.z + distance * std::cos(pitch) * std::cos(yaw)};

        if (!paused) accumulator += std::min(GetFrameTime(), 0.1f);
        if (single_step) accumulator = dt;
        int substeps = 0;
        while (accumulator >= dt && substeps < 8) {
            const double start = GetTime();
            simulation.step(dt);
            step_ms = (GetTime() - start) * 1000;
            simulation_time += dt;
            accumulator -= dt;
            ++substeps;
        }
        // shortcut: discard excess wall time under load; use offline stepping for exact duration.
        if (substeps == 8) accumulator = 0;

        BeginMode3D(camera);
        if (show_grid) {
            for (int i : std::views::iota(0, 11)) {
                const float t = i / 10.0f;
                DrawLine3D({t, 0, 0}, {t, 0, 1}, {45, 55, 70, 255});
                DrawLine3D({0, 0, t}, {1, 0, t}, {45, 55, 70, 255});
            }
        }
        DrawCubeWires({0.5f, 0.5f, 0.5f}, 1, 1, 1, {100, 115, 135, 255});
        draw_particles(simulation.particles, particle_radius);
        EndMode3D();
        rlImGuiEnd();
        EndDrawing();
        if (smoke && ++frames == 3) {
            const auto *draw_data = ImGui::GetDrawData();
            if (!draw_data || draw_data->TotalVtxCount == 0 || simulation_time <= 0) result = 1;
            TakeScreenshot("viewer-smoke.png");
            break;
        }
    }
    rlImGuiShutdown();
    CloseWindow();
    return result;
}
