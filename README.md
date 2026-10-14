# FlipFluid CPU sandbox

C++23 framework for writing a CPU FLIP solver, with an interactive 3D particle
viewer and Dear ImGui options panel. The included simulation is **gravity and box
collisions**, not a FLIP solver. Particle-to-grid transfers, pressure projection, and grid-to-particle
transfers are yours to implement.

## Build and run

Requires CMake 3.24+, Git, and a C++23 compiler and standard library with OpenMP (GCC 13+ works). The
viewer uses raylib 5.5; CMake uses an installed copy or fetches that version from
GitHub on the first configure. Dear ImGui 1.92.7 and the raylib 5.5 rlImGui backend
are also fetched for the viewer. Simulation computation stays on the CPU; raylib
uses OpenGL to display it.

Tests use Catch2 v3. CMake uses an installed copy or fetches v3.16.1 when
`BUILD_TESTING=ON` (the preset default). Individual Catch2 cases are automatically
registered with CTest.

Run a subset directly with Catch2's tags, for example:
`OMP_NUM_THREADS=4 ./build/debug/flip_tests '[grid]'`.

On Ubuntu/Debian, the viewer's development packages are:

```sh
sudo apt install build-essential cmake git libgl1-mesa-dev libx11-dev libxrandr-dev libxinerama-dev libxcursor-dev libxi-dev
```

```sh
cmake --preset release
cmake --build --preset release -j
ctest --preset release
OMP_NUM_THREADS=4 ./build/release/flip_viewer
```

Use `debug` instead of `release` in those commands for a Debug build in
`build/debug`, with debug symbols and assertions. Debug and Release have separate
build directories. `cmake --list-presets=all` lists the configure, build, and test
presets. These are [standard CMake presets](https://cmake.org/cmake/help/v3.24/manual/cmake-presets.7.html),
which editors such as VS Code's CMake Tools can also use.

The presets leave CPU-specific instructions disabled so binaries remain portable.
For local CPU optimization, configure with `cmake --preset release -DFLIP_NATIVE=ON`.
Use a Release build for SIMD optimization. macOS Clang needs a separately
installed OpenMP runtime; it has not been verified here.

The viewer starts paused:

| Input | Action |
| --- | --- |
| Space | Play / pause |
| N | Advance one step while paused |
| R | Reset particles and grid |
| G | Toggle the floor reference grid |
| Right mouse drag | Orbit camera |
| Mouse wheel | Zoom |
| Escape | Quit |

The unit cube is the simulation domain, with Y pointing up. The ImGui panel has
play/pause, step, reset, timestep, CPU thread count, particle size, and floor grid
controls. Diagnostics show maximum particle speed, maximum absolute grid
divergence, and timings for gravity, advection, and collisions. Divergence is
computed from the face velocities; the demo grid is unused, so it starts at zero.
Diagnostics are sampled before advancing the next frame. Collapse that section
to skip the diagnostic scans; their cost is excluded from step timings. Turn on **ImGui widget examples** to browse sliders,
inputs, plots, and other widgets. Camera input and simulation shortcuts respect
ImGui's mouse and keyboard capture. Escape quits globally. The floor grid is a
visual reference, not the MAC cell grid.

For development without graphics:

```sh
cmake --preset headless-release
cmake --build --preset headless-release -j
ctest --preset headless-release
OMP_NUM_THREADS=4 ./build/headless-release/flip_headless
```

Use `headless-debug` for a Debug build without graphics. Local preset overrides
belong in `CMakeUserPresets.json`, which is ignored by Git.

To build the headless runner without downloading dependencies, configure with
`cmake --preset headless-release -DBUILD_TESTING=OFF`. Reconfigure with
`-DBUILD_TESTING=ON` to restore tests.

The headless executable advances 240 fixed steps and prints time per step. This
is a quick timing tool for the demo, not a representative FLIP benchmark.

## Where to implement algorithms

- `include/flip/simulation.hpp`: particle arrays, MAC grid data, diagnostics, and stage timings.
- `include/flip/parallel.hpp`: OpenMP work partitioning with range algorithms.
- `src/simulation.cpp`: initialization, `Simulation::step(dt)`, and example CPU kernels.
- `src/viewer.cpp`: camera, controls, and rendering; no solver logic.
- `src/headless.cpp`: the same simulation core without rendering.
- `tests/core.cpp`: Catch2 cases for indexing, reset, invalid inputs, integration,
  box bounds, and identical results with one and four threads.

Extend `Simulation::step` directly, adding functions as you implement stages:

1. Classify cells and transfer particle velocities to the grid, accumulating weights.
2. Enforce boundaries and save pre-update grid velocities in `u_previous`,
   `v_previous`, and `w_previous`.
3. Apply grid forces and compute divergence.
4. Solve pressure and project grid velocities to remove divergence.
5. Extrapolate velocities into air as needed for interpolation.
6. Interpolate updated velocities and their changes to particles for PIC/FLIP blending.
7. Advect particles and handle boundaries.

Replace the demo's particle gravity with grid forces at that point. Grid arrays
start at zero and are otherwise unused by the demo. Allocate cell markers,
transfer weights, and pressure solver workspace when your algorithms need them.

## Adding ImGui options

Add widgets inside the `ImGui::Begin("Simulation", ...)` block in
`src/viewer.cpp`. Bind them directly to viewer state or to fields you add to
`Simulation`; the simulation runs after the panel, so changes take effect in
the next step. For example, the existing display size control is:

```cpp
ImGui::SliderFloat("Particle size", &particle_radius, 0.001f, 0.012f, "%.3f");
```

Use `ImGui::Begin` / `ImGui::End` to add another panel before `rlImGuiEnd()`.
The bundled demo window includes source examples in `imgui_demo.cpp`. UI layout
is kept in memory for the session; no settings file is written. The headless
build has no ImGui or raylib dependency.

## Data layout and parallel kernels

Particles use separate `std::vector<float>` arrays: `x/y/z` and `vx/vy/vz`.
Keep all six lengths equal using `Particles::resize`. The viewer reads the arrays
after a step completes; rendering stays on the main thread. Do not resize or
modify the arrays concurrently with a kernel or renderer. Check finite positions
and velocities at your own import boundaries if you add external data.

The MAC grid has 32 cells per axis and spacing `h = 1/32`; change
`MacGrid::resolution` to choose another size. `Field3D` stores x fastest:
`index(i,j,k) = (k * ny + j) * nx + i`. Access through `field(i,j,k)` or the
contiguous `field.values` vector. Accessors assert bounds in Debug builds; kernel
indexing must be valid in Release builds.

| Field | Dimensions | Sample position |
| --- | --- | --- |
| `u` | `(n+1, n, n)` | `(i, j+0.5, k+0.5) * h` |
| `v` | `(n, n+1, n)` | `(i+0.5, j, k+0.5) * h` |
| `w` | `(n, n, n+1)` | `(i+0.5, j+0.5, k) * h` |
| `pressure`, `divergence` | `(n, n, n)` | `(i+0.5, j+0.5, k+0.5) * h` |

OpenMP divides work among threads; `parallel_for_each` uses
`std::ranges::for_each` over each thread's contiguous element range. Independent
particle kernels are written as:

```cpp
#include "flip/parallel.hpp"

flip::parallel_for_each(particles.vy, [dt](float& velocity) {
    velocity -= 9.81f * dt;
});
```

The helper returns after all workers finish. Each element is visited once, including
when the count is not divisible by the number of threads. Do not share mutable
state between iterations. Particle components are joined with `std::views::zip`, so kernels operate on
position and velocity references directly. Grid traversal uses
`for (auto [i, j, k] : field.cells())`, which yields coordinates in x-fastest
storage order. Fills and checks use range algorithms; repeated timesteps use
`std::views::repeat`. Numeric `iota` ranges are used only to construct coordinate
axes and reference grids. The zip and Cartesian views require a C++23 standard
library; [GCC 13 added these](https://gcc.gnu.org/gcc-13/changes.html).

The compiler vectorizes the algorithms inside each thread's chunk in optimized
builds. GCC's `omp simd` rejects class-based range iterators, so the helper uses automatic
vectorization instead. Verify your own kernels with GCC's
`-fopt-info-vec-optimized`; vectorization depends on the loop, compiler, and CPU.
Gravity and advection were verified with GCC. The arrays use normal vector
alignment, and no fast-math flags are enabled.

`OMP_NUM_THREADS` controls workers; try 1, 4, and 8 to measure overhead.
The default OpenMP limit can be excessive for this small demo. For explicit
pinning, try `OMP_PROC_BIND=close OMP_PLACES=cores`.

Particle-to-grid scattering has shared writes: do **not** copy the independent
particle loop pattern into that stage. Choose atomics, cell-owned gathering, or
thread-local accumulation with a reduction. Likewise, use separate input and
output buffers for a parallel Jacobi pressure iteration; an in-place update has
different dependencies.

The viewer starts with a fixed `1/120` second step, adjustable in ImGui, and limits catch-up work to eight
steps per frame. Under load it discards excess wall time to keep controls usable.
Add a CFL-based substep rule when your FLIP velocities require one. The headless
runner advances an exact number of steps. The demo renderer draws small crosses;
replace it with a particle buffer renderer if drawing becomes your bottleneck.

References: [raylib](https://github.com/raysan5/raylib),
[Dear ImGui](https://github.com/ocornut/imgui),
[rlImGui integration](https://github.com/raylib-extras/rlImGui),
[Catch2 CMake integration](https://github.com/catchorg/Catch2/blob/devel/docs/cmake-integration.md),
[OpenMP parallel SIMD loops](https://www.openmp.org/spec-html/5.0/openmpsu67.html),
[GCC OpenMP](https://gcc.gnu.org/onlinedocs/gcc/OpenMP.html).

## Development conveniences

Install the recommended VS Code CMake Tools and C/C++ extensions. Select the
`debug` configure/build preset and a launch target (`flip_viewer`, `flip_headless`,
or `flip_tests`), then press F5 with **Debug selected CMake target**. CMake Tools
builds the selected target first. The supplied debugger configuration uses GDB
on Linux and four OpenMP threads. Install GDB with `sudo apt install gdb` if needed;
use a normal Debug preset for interactive debugging, because leak detection does
not work under a debugger.

`.clang-format` defines the C++ style; format on save is enabled for C++ files.
To format manually, use `clang-format -i include/flip/*.hpp src/*.cpp tests/*.cpp`.
The C/C++ extension provides a bundled formatter; install `clang-format` separately
if you want to use the CLI.

For memory and undefined behavior checks:

```sh
cmake --preset sanitizers
cmake --build --preset sanitizers -j
ctest --preset sanitizers
```

This headless Debug preset instruments project code with AddressSanitizer and
UndefinedBehaviorSanitizer on GCC/Clang. UBSan errors fail tests rather than
allowing execution to continue. It is a correctness build, not a performance
benchmark. Stage timers add a small clock-reading overhead even in normal builds.

GitHub Actions runs the headless Debug, Release, and sanitizer tests on pushes
and pull requests. It can also be run manually from the Actions tab. CI uses
Linux; the 3D viewer is checked locally rather than opened on CI runners.
