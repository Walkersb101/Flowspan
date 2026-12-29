# Flowspan

Flowspan is a C++23 project for coupling independently running fluid
simulations. Each solver owns its equations, state, and clock; coupling owns
explicit physical exchanges; synchronization owns time windows and replay; MPI
is pure transport. See [AGENTS.md](AGENTS.md) for the project ethos and
engineering rules, and [docs/TODO.md](docs/TODO.md) for the active backlog.
OpenMP parallelizes transfers, pressure projection, and particle updates.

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

### Build directories

`build/` is the single generated output root. Each preset has its own
subdirectory because CMake caches compiler settings and dependencies for each
configuration. A typical setup needs only `build/release` or
`build/headless-release`. Coverage uses `build/coverage`. Put custom build
directories under the same root, such as `build/mpi`.

If a CMake cache still refers to a previous checkout location, configure
the affected preset with `--fresh` before building.

For development without graphics:

```sh
cmake --preset headless-release
cmake --build --preset headless-release -j
ctest --preset headless-release
OMP_NUM_THREADS=4 ./build/headless-release/flip_headless
```

Use `headless-debug` for a Debug build without graphics. Local preset overrides
belong in `CMakeUserPresets.json`, which is ignored by Git.

To build the headless runner without Catch2 or viewer downloads, configure
with `cmake --preset headless-release -DBUILD_TESTING=OFF`. Note that `spdlog`
is still fetched via CMake if not already installed on the system. Reconfigure
with `-DBUILD_TESTING=ON` to restore tests.

The headless executable advances 240 fixed steps and prints time per step. This
is a quick timing tool for the demo, not a representative FLIP benchmark.

## Find your way around

| I want to work on | Start here |
|---|---|
| Interactive viewer, scenario editor, and rendering | [apps/viewer](apps/viewer) · [viewer guide](docs/guides/viewer.md) |
| Fixed-step headless runner | [apps/headless](apps/headless) |
| In-process and MPI wave benchmarks | [apps/wave](apps/wave) · [benchmark guide](docs/guides/wave.md) |
| Solver performance benchmark app | [apps/benchmark](apps/benchmark) |
| Waterfall scene driver | [apps/waterfall](apps/waterfall) |
| Single-domain FLIP equations and step | [include/flip](include/flip) · [src/flip](src/flip) · [solver guide](docs/methods/flip.md) |
| Split-domain FLIP, pressure halos, and marker migration | [split API](include/flip/split.hpp) · [src/flip/split](src/flip/split) |
| Chimera overlapping-grid FLIP and MPI peer | [Chimera API](include/flip/chimera.hpp) · [apps/chimera](apps/chimera) |
| D3Q19 LBM air solver, nested grids, and MPI peer | [include/lbm](include/lbm) · [src/lbm](src/lbm) · [apps/lbm](apps/lbm) |
| SPH liquid-fragment solver | [include/sph](include/sph) · [src/sph](src/sph) · [tests/sph](tests/sph) |
| Spray, mist, and foam transport | [Spray API](include/spray) · [spray tests](tests/spray) |
| Fluid–fluid and wind–water coupling | [include/coupling](include/coupling) · [src/coupling](src/coupling) · [apps/coupling](apps/coupling) |
| Time windows, acceptance, and peer protocol | [include/sync](include/sync) · [src/sync](src/sync) |
| MPI message transport | [include/mpi](include/mpi) · [src/mpi](src/mpi) |
| Lattices, fields, sampling, and particle storage | [include/sim](include/sim) |
| Blender add-on and scene builder | [blender/flowspan_addon](blender/flowspan_addon) · [waterfall script](blender/build_waterfall_scene.py) |
| Component and application tests | [tests](tests) · [tests/apps](tests/apps) |
| Fluid coupling roadmap and research priorities | [Coupling roadmap](docs/research/coupling-roadmap.md) · [Research priorities](docs/research/priorities.md) · [TODO](docs/TODO.md) |
| Numerical methods, design decisions, and verification results | [Documentation index](docs/README.md) |

The wave benchmark's [scenario](apps/wave/scenario.hpp) is shared by its
[in-process runner](apps/wave/local.cpp) and [MPI runner](apps/wave/mpi.cpp).
[Metrics](apps/wave/metrics.hpp) compares the in-process split tank with
the unsplit reference. [The plotting script](apps/wave/plot.py) reads its CSV.

Applications assemble solvers and transports. Solvers own their equations and
boundary data. Synchronization owns time windows, acceptance, and replay. MPI
implements the transport contract and has no solver dependency. In-process
equal-step and multirate split-tank coupling are implemented; see the
[coupling roadmap](docs/research/coupling-roadmap.md) and
[TODO](docs/TODO.md) for active milestones.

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

## Coverage

Run `uv run tools/coverage.py` with GCC, gcov, CMake, Open MPI and the
viewer development dependencies installed. The command builds the Debug
suite with MPI and the viewer enabled, runs it with coverage counters,
then measures both full-length command-line simulations with instrumented
drivers and optimized solver libraries. The Debug suite measures the solver
itself. Viewer tests script UI and drawing calls without opening a display.

Open `build/coverage/index.html` for line and branch details. The report
covers project C++ in `apps`, `include` and `src`, merging template
instances by source line and ignoring non-code lines such as closing braces.
Tests and dependency sources are outside the metric. The report measures
the current Linux configuration, with four pressure sweeps per exchange.
Use the other pressure widths and sanitizer presets for separate regressions.

Coverage reports help identify untested behavior. CI runs the instrumented
tests and reports coverage numbers without a minimum percentage.
