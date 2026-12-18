#include <imgui.h>
#include <omp.h>
#include <raylib.h>
#include <rlImGui.h>
#include <rlgl.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

int flip_viewer_main(int argc, char **argv);

namespace {
template <class T>
using Triple = std::array<T, 3>;

struct Input {
  bool window_open = true;
  bool editor = false;
  bool diagnostics = false;
  bool capture_keyboard = false;
  bool capture_mouse = false;
  bool drag = false;
  bool demo_checkbox = false;
  bool grid_checkbox = false;
  bool change_threads = false;
  Vector2 mouse_delta{};
  float wheel = 0;
  float elapsed = 0;
  std::vector<int> keys{};
  std::string_view click{};
  std::optional<Triple<float>> origin, size, velocity;
  std::optional<Triple<int>> samples;
  std::optional<float> dt, radius, flip_ratio, vorticity;
  std::optional<int> mode;
  bool toggle_apic = false;
};

struct Cube {
  Vector3 center;
  Vector3 size;
};

struct Output {
  Camera3D camera{};
  int grid_lines = 0;
  int vertices = 0;
  int clock_reads = 0;
  int mouse_reads = 0;
  int keyboard_reads = 0;
  bool demo_shown = false;
  bool apply_disabled = false;
  bool step_disabled = false;
  bool flip_ratio_disabled = false;
  bool shows_time_step = false;
  bool shows_particle_size = false;
  std::optional<float> flip_ratio, vorticity;
  std::optional<bool> apic;
  Vector3 first_vertex{}, second_vertex{};
  std::vector<Cube> cubes;
  std::vector<std::string> text;
};

struct Script {
  std::vector<Input> inputs;
  std::vector<Output> outputs;
  bool ready = true;
  bool setup = false;
  bool shutdown = false;
  bool closed = false;
  int screenshots = 0;
  int draw_data_reads = 0;
  int draw_vertices = 12;
  bool null_draw_data = false;
};

Script script;
ImGuiIO io;
ImDrawData draw_data;
std::size_t frame_index = 0;
bool disabled = false;

void check(bool condition, std::string_view message) {
  if (condition) return;
  std::fprintf(stderr, "Viewer test failed on frame %zu: %.*s\n", frame_index,
               static_cast<int>(message.size()), message.data());
  std::exit(EXIT_FAILURE);
}

const Input &input() { return script.inputs.at(frame_index); }
Output &output() { return script.outputs.at(frame_index); }

bool near(float actual, float expected) {
  return std::abs(actual - expected) < 1e-5f;
}

void check_vector(Vector3 actual, Vector3 expected, std::string_view message) {
  check(near(actual.x, expected.x) && near(actual.y, expected.y) &&
            near(actual.z, expected.z),
        message);
}

bool has_text(const Output &frame, std::string_view prefix) {
  return std::ranges::any_of(frame.text, [prefix](const std::string &text) {
    return text.starts_with(prefix);
  });
}

void record_text(const char *format, va_list args) {
  char buffer[256];
  std::vsnprintf(buffer, sizeof(buffer), format, args);
  output().text.emplace_back(buffer);
}

int run(Script next, bool smoke = false) {
  script = std::move(next);
  frame_index = 0;
  disabled = false;
  char executable[] = "flip_viewer";
  char flag[] = "--smoke";
  char *argv[] = {executable, flag, nullptr};
  const int result = flip_viewer_main(smoke ? 2 : 1, argv);
  check(script.setup == script.ready,
        "initialize UI only after successful window creation");
  check(script.shutdown == script.ready && script.closed == script.ready,
        "clean shutdown");
  check(frame_index == script.outputs.size(), "every rendered frame completed");
  return result;
}
}  // namespace

// Script the UI and drawing API boundary. The application's simulation and all
// of its input handling, timing, and geometry calculations run unmodified.
ImGuiIO::ImGuiIO()
    : IniFilename("test.ini"),
      WantCaptureMouse(false),
      WantCaptureKeyboard(false) {}
void ImDrawData::Clear() { TotalVtxCount = 0; }

namespace ImGui {
void MemFree(void *memory) { std::free(memory); }
ImGuiIO &GetIO() { return io; }
ImDrawData *GetDrawData() {
  ++script.draw_data_reads;
  draw_data.TotalVtxCount = script.draw_vertices;
  return script.null_draw_data ? nullptr : &draw_data;
}

void SetNextWindowPos(const ImVec2 &, ImGuiCond, const ImVec2 &) {}
void SetNextWindowSize(const ImVec2 &, ImGuiCond) {}
bool Begin(const char *, bool *, ImGuiWindowFlags) {
  return input().window_open;
}
void End() {}
void SameLine(float, float) {}
void Separator() {}
void TextUnformatted(const char *, const char *) {}
void Text(const char *format, ...) {
  va_list args;
  va_start(args, format);
  record_text(format, args);
  va_end(args);
}
void TextColored(const ImVec4 &, const char *format, ...) {
  va_list args;
  va_start(args, format);
  record_text(format, args);
  va_end(args);
}

void BeginDisabled(bool value) { disabled = value; }
void EndDisabled() { disabled = false; }
bool Button(const char *label, const ImVec2 &) {
  const std::string_view name = label;
  if (name == "Apply and pause") output().apply_disabled = disabled;
  if (name == "Step") output().step_disabled = disabled;
  return !disabled && name == input().click;
}

bool CollapsingHeader(const char *label, ImGuiTreeNodeFlags) {
  const std::string_view name = label;
  if (name == "Scenario editor") return input().editor;
  if (name == "Solver" || name == "Display") return true;
  check(name == "Diagnostics", "unexpected collapsing header");
  return input().diagnostics;
}

bool SliderFloat3(const char *label, float *value, float, float, const char *,
                  ImGuiSliderFlags) {
  const std::string_view name = label;
  check(name == "Origin" || name == "Size" || name == "Velocity",
        "unexpected scenario slider");
  const auto &next = name == "Origin" ? input().origin
                     : name == "Size" ? input().size
                                      : input().velocity;
  if (next) std::ranges::copy(*next, value);
  return next.has_value();
}

bool SliderInt3(const char *label, int *value, int, int, const char *,
                ImGuiSliderFlags) {
  check(std::string_view(label) == "Samples", "unexpected sample slider");
  if (input().samples) std::ranges::copy(*input().samples, value);
  return input().samples.has_value();
}

bool SliderInt(const char *label, int *value, int, int, const char *,
               ImGuiSliderFlags) {
  check(std::string_view(label) == "CPU threads", "unexpected integer slider");
  if (input().change_threads) *value = 1;
  return input().change_threads;
}

bool SliderFloat(const char *label, float *value, float, float, const char *,
                 ImGuiSliderFlags) {
  const std::string_view name = label;
  check(name == "Time step (s)" || name == "Particle size" ||
            name == "FLIP ratio" || name == "Vorticity" ||
            name == "Wind X (m/s^2)" || name == "Air drag",
        "unexpected float slider");
  if (name == "Wind X (m/s^2)" || name == "Air drag") return false;
  if (name == "Time step (s)") output().shows_time_step = true;
  if (name == "Particle size") output().shows_particle_size = true;
  if (name == "FLIP ratio") {
    output().flip_ratio = *value;
    output().flip_ratio_disabled = disabled;
  }
  if (name == "Vorticity") output().vorticity = *value;
  const auto &next = name == "Time step (s)"   ? input().dt
                     : name == "Particle size" ? input().radius
                     : name == "Vorticity"     ? input().vorticity
                                               : input().flip_ratio;
  if (disabled || !next) return false;
  *value = *next;
  return true;
}

bool Checkbox(const char *label, bool *value) {
  const std::string_view name = label;
  check(name == "Floor grid" || name == "ImGui widget examples" ||
            name == "APIC transfer" || name == "Wind gust" ||
            name == "Air vectors",
        "unexpected checkbox");
  if (name == "Wind gust" || name == "Air vectors") return false;
  if (name == "APIC transfer") {
    output().apic = *value;
    if (input().toggle_apic) *value = !*value;
    return input().toggle_apic;
  }
  const bool changed =
      name == "Floor grid" ? input().grid_checkbox : input().demo_checkbox;
  if (changed) *value = !*value;
  return changed;
}
bool Combo(const char *label, int *value, const char *const *, int, int) {
  check(std::string_view(label) == "Mode", "unexpected combo");
  if (!input().mode) return false;
  *value = *input().mode;
  return true;
}
void ShowDemoWindow(bool *) { output().demo_shown = true; }
}  // namespace ImGui

void rlImGuiSetup(bool) {
  script.setup = true;
  io.IniFilename = "test.ini";
}

void rlImGuiBegin() {
  check(io.IniFilename == nullptr, "viewer disables persistence of UI state");
  io.WantCaptureKeyboard = input().capture_keyboard;
  io.WantCaptureMouse = input().capture_mouse;
}

void rlImGuiEnd() { check(!disabled, "disabled widget scope closed"); }
void rlImGuiShutdown() { script.shutdown = true; }
void SetConfigFlags(unsigned int) {}
void InitWindow(int, int, const char *) {}
bool IsWindowReady() { return script.ready; }
void SetTargetFPS(int) {}
bool WindowShouldClose() { return frame_index >= script.inputs.size(); }
void CloseWindow() { script.closed = true; }
void BeginDrawing() { script.outputs.emplace_back(); }
void ClearBackground(Color) {}
void EndDrawing() { ++frame_index; }
bool IsKeyPressed(int key) {
  ++output().keyboard_reads;
  return std::ranges::find(input().keys, key) != input().keys.end();
}
bool IsMouseButtonDown(int button) {
  check(button == MOUSE_BUTTON_RIGHT, "orbit uses right drag");
  ++output().mouse_reads;
  return input().drag;
}
Vector2 GetMouseDelta() { return input().mouse_delta; }
float GetMouseWheelMove() { return input().wheel; }
float GetFrameTime() { return input().elapsed; }
double GetTime() {
  // Return exact binary fractions so the displayed step time is deterministic.
  return output().clock_reads++ / 1024.0;
}
void BeginMode3D(Camera3D camera) { output().camera = camera; }
void DrawLine3D(Vector3, Vector3, Color) { ++output().grid_lines; }
void DrawCubeWires(Vector3 center, float width, float height, float depth,
                   Color) {
  output().cubes.push_back({center, {width, height, depth}});
}
void EndMode3D() {}
void rlBegin(int mode) {
  check(mode == RL_LINES, "particles rendered as lines");
}
void rlColor4ub(unsigned char, unsigned char, unsigned char, unsigned char) {}
void rlVertex3f(float x, float y, float z) {
  if (output().vertices == 0) output().first_vertex = {x, y, z};
  if (output().vertices == 1) output().second_vertex = {x, y, z};
  ++output().vertices;
}
void rlEnd() {}
void TakeScreenshot(const char *path) {
  check(std::string_view(path) == "viewer-smoke.png", "smoke screenshot name");
  ++script.screenshots;
}

namespace {
void editor_and_playback() {
  const int original_threads = omp_get_max_threads();
  omp_set_num_threads(2);
  check(run({.inputs =
                 {
                     // Invalid drafts can be previewed. A disabled Apply must
                     // preserve the live scenario.
                     {.editor = true,
                      .click = "Apply and pause",
                      .origin = Triple<float>{0.9f, 0.35f, 0.25f}},
                     {.editor = true, .click = "Revert"},
                     {.editor = true,
                      .change_threads = true,
                      .keys = {KEY_SPACE, KEY_N, KEY_R},
                      .click = "Apply and pause",
                      .origin = Triple<float>{0.25f, 0.25f, 0.25f},
                      .size = Triple<float>{0.25f, 0.25f, 0.25f},
                      .velocity = Triple<float>{0.5f, 0, 0},
                      .samples = Triple<int>{2, 2, 2},
                      .radius = 0.01f,
                      .flip_ratio = 0.5f},
                     {.editor = true, .diagnostics = true, .click = "Step"},
                     {.editor = true, .click = "Defaults"},
                     {.editor = true},
                     {.editor = true, .click = "Revert"},
                     {.editor = true, .keys = {KEY_R}},
                     {.capture_keyboard = true,
                      .keys = {KEY_SPACE, KEY_N, KEY_R, KEY_G}},
                     {.keys = {KEY_N}},
                     {.elapsed = 1.0f, .click = "Play"},
                     {.elapsed = 0.005f, .click = "Step"},
                     {.elapsed = 0.005f, .dt = 0.01f},
                     {.elapsed = 0.006f},
                     {.elapsed = 1.0f, .click = "Pause"},
                     {.keys = {KEY_SPACE}},
                     {.elapsed = 1.0f, .keys = {KEY_SPACE}, .click = "Reset"},
                     {.diagnostics = true},
                     {.elapsed = 1.0f, .keys = {KEY_SPACE}, .dt = 0.03f},
                 }}) == 0,
        "interactive viewer exit");
  const auto &f = script.outputs;
  check(f.size() == 19, "all interaction frames ran");
  check(f[0].apply_disabled &&
            has_text(f[0], "Block extends outside the box") &&
            f[0].vertices == 32 * 32 * 32 * 6,
        "invalid draft preview and disabled apply");
  check_vector(f[0].cubes.at(1).center, {1.15f, 0.60f, 0.50f},
               "invalid draft preview center");
  check_vector(f[1].cubes.at(1).center, {0.35f, 0.60f, 0.50f},
               "revert restores the draft");
  check(f[2].vertices == 48 && f[2].clock_reads == 0 && !f[2].apply_disabled,
        "apply changes particle count, pauses, and consumes queued commands");
  check_vector(f[2].cubes.at(1).size, {0.25f, 0.25f, 0.25f},
               "edited preview size");
  check(near(f[2].second_vertex.x - f[2].first_vertex.x, 0.02f),
        "particle size slider");
  check(omp_get_max_threads() == 1, "CPU thread slider updates OpenMP");
  omp_set_num_threads(original_threads);
  check(!f[3].step_disabled && f[3].clock_reads == 2,
        "Step button runs one timestep");
  check(has_text(f[4], "t = 0.01 s | 0.977 ms/step"),
        "single-step time and measured duration");
  check(has_text(f[3], "Paused | 8 particles") &&
            has_text(f[3], "Max particle speed: 0.5000 units/s"),
        "applied scenario and speed");
  for (auto label :
       {"Fluid max |div|:", "Particle to grid:", "Gravity:", "Projection:",
        "Grid to particle:", "Advection:", "Collisions:"})
    check(has_text(f[3], label), label);
  check(f[5].vertices == 48, "Defaults changes only the draft");
  check_vector(f[5].cubes.at(1).size, {0.5f, 0.5f, 0.5f},
               "defaults restore draft size");
  check_vector(f[6].cubes.at(1).size, {0.25f, 0.25f, 0.25f},
               "revert restores applied size");
  check_vector(f[7].first_vertex, f[2].first_vertex,
               "reset restores applied particle positions");
  check(f[8].keyboard_reads == 0 && f[8].clock_reads == 0 &&
            f[8].grid_lines == 22,
        "keyboard capture blocks shortcuts");
  check(f[9].clock_reads == 2, "N runs one timestep while paused");
  check(f[10].clock_reads == 16, "play caps a long frame at eight substeps");
  check(f[11].step_disabled && f[11].clock_reads == 0,
        "running disables Step and drops backlog");
  check(f[12].clock_reads == 0 && f[13].clock_reads == 2,
        "timestep change clears old accumulator");
  check(f[14].clock_reads == 0 && f[15].clock_reads == 0 &&
            f[16].clock_reads == 0,
        "Pause and Space toggle playback");
  check(has_text(f[17], "Paused | 8 particles") &&
            has_text(f[17], "t = 0.00 s | 0.000 ms/step"),
        "reset clears time and step timing");
  check(f[18].clock_reads == 6,
        "frame time is clamped to 0.1 seconds before accumulating");
}

void camera_and_overlays() {
  check(run({.inputs =
                 {
                     {},
                     {.capture_mouse = true,
                      .drag = true,
                      .mouse_delta = {100, 500},
                      .wheel = 100},
                     {.drag = true,
                      .demo_checkbox = true,
                      .mouse_delta = {100, 500},
                      .wheel = 100,
                      .keys = {KEY_G}},
                     {.drag = true,
                      .demo_checkbox = true,
                      .grid_checkbox = true,
                      .mouse_delta = {0, -1000},
                      .wheel = -100},
                     {.window_open = false},
                 }}) == 0,
        "camera script exit");
  const auto &f = script.outputs;
  check(f.size() == 5, "all camera frames ran");
  check(f[1].mouse_reads == 0, "mouse capture suppresses orbit input");
  check_vector(f[1].camera.position, f[0].camera.position,
               "captured mouse cannot move camera");
  // These positions use yaw 0.2 and pitch at each clamp, at radii 0.8 and 6.
  check_vector(f[2].camera.position, {0.527013f, 1.288360f, 0.633263f},
               "orbit and zoom in clamps");
  check_vector(f[3].camera.position, {0.702604f, -5.412699f, 1.499475f},
               "orbit and zoom out clamps");
  check(f[2].grid_lines == 0 && f[3].grid_lines == 22,
        "G and checkbox toggle floor grid");
  check(f[2].demo_shown && !f[3].demo_shown, "widget examples toggle");
  check(f[4].text.empty() && f[4].cubes.size() == 1,
        "collapsed UI still renders scene");
}

void mode_controls() {
  check(
      run({.inputs =
               {
                   {.flip_ratio = 0.25f, .vorticity = 2.0f},
                   {.mode = 4},
                   {.flip_ratio = 0.5f, .vorticity = 1.0f, .toggle_apic = true},
                   {.click = "Reset"},
                   {},
                   {.mode = 3},
                   {.keys = {KEY_N}, .dt = 0.03f},
                   {.keys = {KEY_N}},
                   {},
                   {.mode = 0},
               }}) == 0,
      "mode controls script exit");
  const auto &f = script.outputs;
  check(f[1].apic == true && f[1].vorticity == 4.0f && f[1].flip_ratio_disabled,
        "waterfall controls reflect its initial APIC and vorticity settings");
  check(f[3].apic == false && f[3].vorticity == 1.0f &&
            f[3].flip_ratio == 0.5f && !f[3].flip_ratio_disabled,
        "waterfall controls reflect edited settings");
  check(f[4].apic == true && f[4].vorticity == 4.0f && f[4].flip_ratio_disabled,
        "waterfall reset restores its scene controls");
  check(!f[5].apic && !f[5].vorticity && !f[5].flip_ratio &&
            !f[5].shows_time_step && !f[5].shows_particle_size,
        "LBM hides particle and variable timestep controls");
  check(f[6].clock_reads == 2 && f[7].clock_reads == 2 &&
            has_text(f[8], "t = 0.00 s | 0.977 ms/step"),
        "two single LBM steps advance by a total of 0.004 seconds");
  check(
      f[9].apic == false && f[9].vorticity == 2.0f && f[9].flip_ratio == 0.25f,
      "standalone FLIP keeps its own transfer settings");
}

void smoke_paths() {
  check(run({.ready = false}) == 1 && script.outputs.empty(),
        "window initialization failure");

  const std::vector<Input> moving{{.elapsed = 0.02f}, {}, {}, {}};
  check(run({.inputs = moving}, true) == 0, "smoke success");
  check(script.outputs.size() == 3 && script.screenshots == 1 &&
            script.draw_data_reads == 1,
        "smoke evaluates and saves screenshot on frame three");

  check(run({.inputs = moving, .draw_vertices = 0}, true) == 1,
        "smoke rejects empty draw data");
  check(run({.inputs = moving, .null_draw_data = true}, true) == 1,
        "smoke rejects missing draw data");
  check(run({.inputs = {{}, {}, {}}}, true) == 1,
        "smoke rejects a simulation with no elapsed time");
}
}  // namespace

int main() {
  editor_and_playback();
  camera_and_overlays();
  mode_controls();
  smoke_paths();
}
