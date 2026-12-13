# FlipFluid CPU sandbox

A C++23 CPU FLIP liquid solver with an interactive 3D particle viewer and Dear
ImGui controls. The initial scene drops 32,768 particles into a closed unit cube.
OpenMP parallelizes the transfers, pressure projection, and particle updates.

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
play/pause, step, reset, timestep, CPU thread count, FLIP ratio, particle size,
and floor grid controls. The default blend is 95% FLIP and 5% PIC. Set the ratio
to zero for pure PIC or one for pure FLIP. Diagnostics show maximum particle
speed, maximum absolute divergence in fluid cells after projection, and stage timings.
Diagnostics are sampled before advancing the next frame. Collapse that section
to skip the diagnostic scans; their cost is excluded from step timings. Turn on **ImGui widget examples** to browse sliders,
inputs, plots, and other widgets. Camera input and simulation shortcuts respect
ImGui's mouse and keyboard capture. Escape quits globally. The floor grid is a
visual reference, not the MAC cell grid.

### Scenario editor

Open **Scenario editor** to preview a block in orange. Origin sets its lower
corner in the unit cube. Size sets its extent along each axis, and Velocity
sets its initial motion in units per second. Samples sets the number of
particles on each axis, from 1 to 80 (512,000 total at the maximum).
The simulation grid stays at 32³. **Apply and pause** makes the draft the new
starting state. **Reset** replays that state, **Revert** restores its settings
in the editor, and **Defaults** loads the original draft. Edits last for the
viewer session.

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

## Component map

Start in [apps](apps) for executable entry points. Each executable chooses
its solver and transport. Public contracts live under [include](include).
Implementation files and private numerical helpers live under [src](src).

| CMake target | Where to work | Responsibility |
|---|---|---|
| `sim` | [include/sim](include/sim) | Lattices, fields, particle storage, sampling and analytical models |
| `sim_sync` | [include/sync](include/sync) and [src/sync](src/sync) | Time windows, accepted state, peer agreement and in-process exchange |
| `flip_core` | [src/flip](src/flip) | Single-domain FLIP step, transfers, extrapolation, pressure and walls |
| `flip_split` | [src/flip/split](src/flip/split) | Per-domain FLIP, pressure halos, particle migration and the two-domain driver |
| `sim_mpi` | [src/mpi](src/mpi) | Optional MPI transport, packet validation and traffic counters |
| `flip_ui` | [cmake/Viewer.cmake](cmake/Viewer.cmake) | Optional graphics dependencies for [the viewer](apps/viewer.cpp) |

The ordinary solver and viewer build without MPI. The split solver talks
to a peer through the exchange contract. The MPI implementation has no
dependency on FLIP or the wave benchmark. A new transport implements that
contract and is selected by an application. The split tank still requires
identical timesteps. The general time-window helper permits local substeps
for participants that implement the necessary exchange semantics.

Add sources to the nearest component's `CMakeLists.txt` and regression
cases to the matching directory under [tests](tests). The existing
`flip_tests` executable runs all Catch2 cases.

## Solver stages

[Simulation::step](src/flip/simulation.cpp) coordinates the timestep.
[Transfer](src/flip/transfer.cpp) contains both directions of particle-grid
exchange. [Extrapolation](src/flip/extrapolation.cpp) builds and applies
velocity stencils. [Projection](src/flip/projection.cpp) enforces box walls
and solves for free-surface pressure.

Each call to `Simulation::step(dt)` performs these stages.

1. Classify cells and accumulate weighted particle velocities on staggered faces.
2. Set wall-normal velocities to zero, extrapolate into air, and save the face velocities.
3. Apply gravity to interior vertical faces touching fluid.
4. Solve for pressure and subtract its gradient to reduce fluid divergence.
5. Extrapolate again and blend the sampled grid velocity (PIC) with the particle's
   old velocity plus the sampled grid change (FLIP).
6. Advect particles and handle collisions with the box.

Each step rebuilds the cell markers, face velocities, and transfer weights from
the particles at the start of the step. Occupied cells are fluid and all other
cells are air. Trilinear weights are clamped at the domain edges. Each face
stores the weighted mean of its contributing particle velocities, or zero if
it has no contributors. The unit cube includes its boundary points, and the
transfer rejects out-of-domain positions and non-finite velocities.

Pressure uses unit density, zero air pressure, and impermeable box walls.
Each step groups fluid cells by checkerboard color and records their six
neighbors. Red-black successive over-relaxation updates only those cells,
with a barrier between colors. The relaxation factor is 1.75 for grids up
to a quarter full and 1.9 for denser grids. Every eight sweeps the solver checks whether maximum
residual is below 1e-4 or 1e-5 times its initial value. It stops after at most
256 sweeps. The displayed divergence shows the remaining error.

## Adding ImGui options

Add widgets inside the `ImGui::Begin("Simulation", ...)` block in
`apps/viewer.cpp`. Bind them directly to viewer state or to fields you add to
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

The optional `parallel_for_each` helper uses
`std::ranges::for_each` over each thread's contiguous element range. An example for independent particles is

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

The grid-to-particle transfer blends current and previous face values once
per component, then samples the result using fixed-base indexed loads.
OpenMP SIMD loops cover input validation, transfer coordinates, normalization,
face blending, and particle sampling. Particle-to-grid transfer computes
coordinates in batches of 64 before accumulating the eight face contributions.
The particle scatter keeps shared face updates ordered. To check your local
build use GCC's `-fopt-info-vec-optimized` and inspect packed arithmetic in
`objdump -dC`. Native Release builds enable the host CPU's instruction set.

`OMP_NUM_THREADS` controls workers; try 1, 4, and 8 to measure overhead.
The default OpenMP limit can be excessive for this small demo. For explicit
pinning, try `OMP_PROC_BIND=close OMP_PLACES=cores`.

Particle-to-grid transfer runs up to four OpenMP sections. One section owns the cell markers
and one owns each of the three face-velocity components and its weights. Each
section visits particles in the same order at every thread count. Velocity
sums and weights are accumulated together for adjacent faces. Small particle
sets run serially to avoid starting a team. During a timestep the cell-marker
section also builds extrapolation masks while the other sections scatter.
The masks identify neighbors in fluid for each destination face in air.
Projection changes the velocities while preserving cell classifications, so
the second pass reuses those masks with the updated values.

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

`.clang-format` selects Google C++ style. VS Code formats on save using the
repository configuration. Run `uv run tools/format.py` to apply the pinned
clang-format 19.1.7 and `uv run tools/format.py --check` to reproduce CI.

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

## Shared simulation primitives

`include/sim` is independent of FLIP and rendering. A lattice defines
x-fastest indexing, spacing, and the lower corner in world coordinates.
A scalar field owns its samples. Its consumer defines their physical meaning
and centering. Staggered face storage supplies the offsets for x-, y-, and
z-normal face samples. Particle columns own their data and borrowed views
are invalidated on resize. Sampling uses clamped index-space coordinates.

The FLIP grid composes these types and owns its pressure, fluid markers,
transfer weights, previous velocity, and transient stencils. Coordinate
scales, walls, gravity, FLIP blending, and the pressure solve remain solver
choices. The scenario editor and renderer stay in the viewer.

The headless runner uses a fixed-duration window with a local step limit.
The coupled-window helper stages copies of both participant states, performs
one explicit exchange at the beginning, and publishes the two trial states
only if exchange and both local advances accept. Participants define their own
step limits and exchange quantities. Callbacks may mutate trial state only
and the helper relies on independent copy semantics. The analytic impulse
test uses a lumped body and a collection of parcels with different local step
limits. It checks momentum conservation and rollback. The copy-based prototype
is intended for small states. The split tank uses its own iterative pressure exchange.

## Split-tank wave benchmark

```sh
cmake --preset headless-release
cmake --build --preset headless-release -j 6
OMP_NUM_THREADS=4 ./build/headless-release/flip_wave build/wave.csv all
MPLBACKEND=Agg uv run --no-project --with matplotlib tools/plot_wave.py build/wave.csv build/wave.png
```

Use `rest`, `left` or `right` instead of `all` to select one case. Each run
compares a split tank with the same particles in an unsplit tank over 288
steps. The plot shows surface heights at x = 0.375 and 0.625. The executable
returns a failure status if a numerical check fails.

Two FLIP instances own 16 × 32 × 32 cells each. The left domain owns the
shared normal velocity at x = 0.5. A particle on that plane belongs to the
right domain. Two columns of neighbouring data support particle transfer
and velocity interpolation. Stable particle IDs preserve deposition order
when particles move between domains.

The pressure solve can use a wider region independently. Set
`FLIP_PRESSURE_BATCH` at configure time to 1, 2, 4 or 8 red-black sweeps
per exchange. The default is 1. Each sweep needs two columns. For example, to try eight
pressure columns and four sweeps per exchange, run

```sh
cmake --preset headless-release -B build/batch4 -DFLIP_BUILD_MPI=ON -DFLIP_PRESSURE_BATCH=4
cmake --build build/batch4 -j 6
OMP_NUM_THREADS=4 ./build/batch4/flip_wave build/batch4/wave.csv all
OMP_NUM_THREADS=1 mpiexec -n 2 ./build/batch4/flip_mpi_wave all 288 --verify
```

The ranks exchange the pressure source once per active solve. Wider batches
also exchange the extended wet mask. After each colour update, the outermost
column of neighbouring values can no longer be used for another update.
The solver shrinks the region it updates by one column and refreshes the
halo at the end of the batch. The residual check still runs every eight
sweeps. Both ranks must use the same batch size.

The right domain predicts wet interface velocities before accepting the
left domain's values. The benchmark requires zero absolute difference in
these predictions, particle positions and velocities, and probe heights
against the matched reference. See the [cluster milestone](research/COUPLING_MILESTONES.md#f1b-run-the-same-tank-in-two-processes).

## Two-process split tank

Enable MPI in a separate build. The default presets keep the solver and
viewer independent of MPI. Use an MPI installation with a C++ compiler
wrapper and launcher from the same distribution.

```sh
cmake --preset headless-release -B build/mpi -DFLIP_BUILD_MPI=ON
cmake --build build/mpi -j 6
ctest --test-dir build/mpi --output-on-failure
OMP_NUM_THREADS=1 mpiexec -n 2 ./build/mpi/flip_mpi_wave all 288 --verify
OMP_NUM_THREADS=1 mpiexec -n 2 ./build/mpi/flip_mpi_wave left 288
```

Use verification to compare the two processes with the in-process split
solver. Use the ordinary `flip_wave` executable to compare that solver
with a single, unsplit tank. Run without verification for performance and
memory measurements so the reference simulation does not affect them.

For two machines, install the same executable and compatible MPI runtime
on each host. The packed messages use native byte order, floating-point
representation and record layout. Use compatible machines and builds.
With Open MPI and a shared working directory, replace
`node-a,node-b` with the allocated hosts and run from the project root.

```sh
OMP_NUM_THREADS=1 mpiexec --host node-a,node-b --map-by ppr:1:node -n 2 \
    -x OMP_NUM_THREADS ./build/mpi/flip_mpi_wave all 288 --verify
```

For an Open MPI TCP check on a single host, use the loopback interface.

```sh
OMP_NUM_THREADS=1 mpiexec -n 2 --mca pml ob1 --mca btl self,tcp \
    --mca btl_tcp_if_include lo ./build/mpi/flip_mpi_wave all 288 --verify
```

Loopback exercises TCP serialization and transport on one machine. It
cannot measure inter-host latency or verify deployment on a cluster.

## Coverage

Run `uv run tools/coverage.py` with GCC, gcov, CMake, Open MPI and the
viewer development dependencies installed. The command builds the Debug
suite with MPI and the viewer enabled, runs it with coverage counters,
then measures both full-length command-line simulations with instrumented
drivers and optimized solver libraries. The Debug suite measures the solver
itself. Viewer tests script UI and drawing calls without opening a display.

Open `build/coverage/index.html` for line and branch details. The line
gate covers project C++ in `apps`, `include` and `src`, merging template
instances by source line and ignoring non-code lines such as closing braces.
Tests and dependency sources are outside the metric. The report measures
the current Linux configuration, with four pressure sweeps per exchange.
Use the other pressure widths and sanitizer presets for separate regressions.
