# Flowspan engineering rules

## 0. Project ethos

Flowspan is a **composable fluid-coupling engine**, not a bespoke CFD research
sandbox. Keep every change aligned with four core principles:

1. **Coupling engine first.** Each solver owns its equations, internal state,
   and clock. Coupling owns explicit physical exchanges (SI units, signs, and
   mass/momentum/work accounting). Synchronization owns time windows, trial
   state, and rollback/replay. MPI is pure transport. Applications and host
   tools (such as Blender) assemble solvers.
2. **One authoritative solver per contract — standard methods first.**
   Prefer well-established, published numerical methods over custom inventions.
   Strengthen the shared solver instead of forking scene-specific paths.
3. **One verified milestone at a time.** Prove isolated reference cases (rest,
   manufactured fields, conservation, refinement) before adding new solvers,
   scenes, or optimizations.
4. **Code close to the math.** Favor straightforward loops, plain standard
   containers, and explicit data ownership. Optimize only after numerical
   correctness is established and profiling proves a real bottleneck.

## Quick Orientation: Repo Map, Target Graph & Fast Commands

**Start here:** [docs/TODO.md](docs/TODO.md) is the authoritative work order;
[docs/README.md](docs/README.md) is the documentation index.

### Component map

| Path | Responsibility |
| --- | --- |
| `include/sim` | Shared primitives: lattices, fields, sampling, particles, transforms, scene config |
| `include/sync` · `src/sync` | Time windows, schedules, acceptance, rollback/replay, in-process peer protocol |
| `include/mpi` · `src/mpi` | Pure MPI transport implementing the sync contract (no solver deps) |
| `include/flip` · `src/flip` | Monolithic FLIP/APIC, split-domain FLIP, Chimera overlap, vorticity, piston fixture |
| `include/lbm` · `src/lbm` | D3Q19 Lattice Boltzmann solver, nested grids, and peer exchange |
| `include/sph` · `src/sph` | Smoothed Particle Hydrodynamics solver for interacting liquid fragments |
| `include/spray` · `src/spray` | Spray, mist field, and whitewater/foam transport (header-only) |
| `include/coupling` · `src/coupling` | Physical exchanges, wind–water coupling, adapters, and world coupler |
| `apps/*` | `viewer`, `headless`, `wave`, `benchmark`, `chimera`, `coupling`, `lbm`, `waterfall` |
| `tests/*` | Catch2 unit/integration suites matching each component plus `tests/apps/{headless,viewer,wave}` and `tests/contracts` |
| `tools/*` | `check.py`, `format.py`, `coverage.py`, `simd_audit.py`, `coupling_survey.py`, `ci/` |
| `blender/flowspan_addon` | Blender add-on and material helpers (plus `blender/build_waterfall_scene.py`) |

### CMake target dependency tree

```text
sim (INTERFACE)
├── sim_sync              [PUBLIC sim; PRIVATE Threads::Threads]
│   └── sim_mpi           [PUBLIC sim_sync, MPI::MPI_CXX]
├── flip_core             [PUBLIC sim, OpenMP::OpenMP_CXX]
│   ├── flip_split        [PUBLIC flip_core, sim_sync]
│   └── flip_piston_fixture [PUBLIC flip_core] (verification fixture only)
├── lbm_core              [PUBLIC sim, OpenMP::OpenMP_CXX]
├── sph_core              [PUBLIC sim; PRIVATE OpenMP::OpenMP_CXX]
├── spray_core (INTERFACE)[INTERFACE sim, OpenMP::OpenMP_CXX]
├── sim_coupling_core     [PUBLIC sim]
│   ├── sim_coupling_adapters   [PUBLIC sim_coupling_core, flip_core, lbm_core]
│   └── sim_coupling (INTERFACE)[INTERFACE sim_coupling_core, adapters, wind_water]
└── sim_coupling_wind_water     [PUBLIC flip_core, lbm_core, spray_core, sim_sync]
```

### Fast verification commands

- **Fast dev check:** `uv run tools/check.py`
- **Sanitizers (ASan/UBSan):** `uv run tools/check.py --sanitizers`
- **Integration (MPI + viewer):** `uv run tools/check.py --integration`
- **Coverage report:** `uv run tools/check.py --coverage` *(or `uv run tools/coverage.py`)*
- **Full handback check:** `uv run tools/check.py --full`
- **Formatting check:** `uv run tools/format.py --check`

## 1. Check the solver boundary before editing

Read this file and any `AGENTS.md` files governing the paths you will touch.
For changes to a numerical method, physical quantity, coupling, or public
interface, identify four things in the initial work update or plan:

1. The solver or component that owns the behavior.
2. The existing implementation and entry points that can be reused.
3. The affected modes and callers, including local, multirate, nested,
   rotated, and MPI paths where applicable.
4. The failing case or other evidence that motivates the change, and the
   tests that will verify it through the supported entry points.

Give delegated implementers and reviewers these same checks. Before handing
back, compare the actual changes against the affected callers. Call out any
new public entry point or numerical path, why it is needed, and which callers
and tests exercise it. For behavior-preserving consolidation, check stage
order, accepted state, and replay as well as the numerical outputs.

## 2. Keep solvers reusable and composable

The current solver contracts are **LBM, FLIP, Spray, and SPH** (with **FFT
Spectral Ocean** planned in [docs/TODO.md](docs/TODO.md)). Each has
one authoritative implementation of its equations and a clear public stepping
contract. This list can grow when a new component owns a distinct physical or
numerical responsibility. A scene, backend, boundary condition, grid layout,
or transport alone is insufficient reason to add a solver.

Applications assemble solvers. Keep scene setup, CLI parsing, presentation,
export, and benchmark reporting in applications. Keep geometry and numerical
primitives independent of solvers. Synchronization owns time windows, protocol,
and acceptance. MPI transports data without owning fluid equations. Solvers
own their equations, internal state, and boundary data. Coupling code owns
the exchange between them, with explicit units, sign conventions, and state
ownership. Account for mass, momentum, or work when the exchange carries it.

Keep shared equations and numerical stages in one place when their units,
assumptions, and numerical order agree. Let drivers supply boundary data and
schedule shared stages. Preserve legitimate ordering and ownership differences
during consolidation. A change to a general feature, such as gravity, time
synchronization, diagnostics, scene configuration, or viewer controls, must
reach every applicable caller through the same contract.

### Reliability before specialization

Strengthen the shared solver before adding a specialization or override.
Accept a measured runtime cost, even twice the cost or more, when increased
resolution, smaller internal timesteps, additional solver work, or stronger
checks are needed for reliable results. Benchmark the cost and verify the
improvement against an independent reference. Optimize the verified method
after its accuracy and stability are established.

Solver blocks should be safe to compose in Blender and other host applications.
Check the full supported control range, including interacting extremes and
coupled boundaries. Substep or refine within configured resource limits when
needed. If a request cannot meet the solver's validity or resource limits,
report the cause before publishing an invalid step. Preserve accepted state
on rejection and make clear what the caller can adjust.

### Standard-method-first gate and research probe budget

Before prototyping any custom numerical discretization—and especially before
adding new persistent particle or cell state—compare Flowspan's exact stage
sequence against 1–2 published methods or reference implementations (for
example, Bridson, Jiang et al. APIC, MantaFlow, or Enright PLS). Do not
implement or pursue a novel, unpublished numerical method without explicit
user approval after presenting that literature comparison.

Cap autonomous numerical probes on an open defect at **two iterations**. A
*probe* is a distinct numerical hypothesis or method change (not baseline
reproduction or instrumentation checks). Record the defect, hypothesis,
measured outcome, and remaining budget in the active investigation doc so a
fresh chat does not restart the allowance. If two focused probes do not
resolve the defect via a clear bug fix or a missing standard textbook stage,
stop, report the measured evidence, and escalate concrete options to the user
instead of spiraling through further prototypes.

### Clean branches and decoupled targets

Keep one active track per branch. Do not mix structural consolidation,
speculative storage/performance rewrites, new scene pipelines, and open
numerical research in the same branch or uncommitted tree. Keep coupling
CMake targets decoupled so consumers link only the solvers they use, and do
not punch scene-specific overloads into core solver stepping contracts.

### Experiments and fixes

Keep numerical probes and generated artifacts under `build/`. Put a durable
manufactured case or benchmark in its matching test or app. A diagnostic may
compare alternative methods. Promoting one to a public solver path requires a
defined owner, supported scope, and verification through the callers it will
serve. Explain any proposed permanent parallel path and discuss it before
exposing a new solver contract.

Fix defects in the shared implementation where they occur. A successful
experiment supports its own result. Close the original defect only after its
regression passes through the production path that failed. Preserve research
evidence and remove superseded implementations after checking their callers.

### Layout

Keep public contracts small in `include/<component>`, implementation in
`src/<component>`, entry points and private app helpers in `apps/<app>`, and
tests in the matching `tests/<component>` or `tests/apps/<app>`. Keep related
entry points together when they run the same workload through different
transports. Register files with their component's CMake target. Keep optional
dependencies optional and check reusable components independently of them.

Use the README as a short component map. Put workflows in `docs/guides/`,
implemented methods in `docs/methods/`, plans and investigations in
`docs/research/`, and measured results in `docs/verification/`. Update the
map or documentation index when boundaries or pages change. Use a separate
subdirectory of `build/` per configuration or benchmark variant. Remove stale
generated trees when replacing them.

## 3. Keep the code close to the math

Use names that identify physical quantities and numerical stages. Define
physical, geometric, and tuning thresholds as named `constexpr` constants.
Document units, grid locations, signs, and boundary conditions where they
matter. Keep roadmap milestone labels in planning documents.

Prefer straightforward loops, data layouts, standard containers, and RAII.
Validate inputs at entry points and assert internal assumptions. Document what
each stage reads, writes, and invalidates, and when cached data is rebuilt.
Make parallel ownership, barriers, and reductions explicit. Preserve
deterministic accumulation where the solver relies on it. If accumulation order
changes, measure its numerical effects across thread counts.

Hand-optimize only after profiling identifies a bottleneck and representative
measurements justify the complexity. Document the assumptions behind an
optimization. Use the native Release build for local SIMD measurements and
inspect generated instructions when a speedup depends on vectorization.
Validate changes to floating-point precision, math flags, or convergence
criteria as numerical changes. Keep portable builds working.

## 4. Verify numerical behavior and report evidence

Reproduce numerical defects on a focused case. Record the hypothesis,
reference, and measured error before changing the method. Test against an
independent expected result, such as hand-computed transfer weights or a
manufactured pressure or velocity field. Give each reproduced defect a
regression that would catch it in the supported path.

A new solver or coupling method needs a physical energy or speed bound over
enough steps to reveal growth and a hydrostatic rest check at every relevant
interface or overlap. Finiteness, divergence, and process exit status alone
are insufficient. Under refinement, compare against stated bounds and check
that uncertainty in a numerical reference is smaller than the change being
judged. Keep the milestone open while material errors remain unexplained,
exceed tolerance, or worsen under refinement without a supported explanation.

Benchmark representative workloads for enough steps to capture their
evolution. Use kernel benchmarks to isolate costs and full simulations to
verify timestep improvements. Match initial conditions, grid and particle
counts, solver settings, accuracy targets, timestep, step count, build flags,
hardware, and threads. Record the revision, commands, and seeds. Report
accuracy alongside performance and disclose differences. When practical,
alternate baseline and candidate runs and give median and spread. Use a
controlled runner for hard timing limits.

Check the component in isolation and its normal entry points in integration.
Review base-path tests when changing a specialized path. Cover relevant
boundary behavior, invalid inputs, exceptions, rejected steps, partial
exchanges, retries, replay, and concurrency. Give peer tests timeouts and
exercise real transports alongside controlled fault injection.

## 5. Required tools and reporting

- Prefer Sol for primary implementation when available; otherwise let the
  active agent proceed with the required verification. Choose the
  lowest-capability model that can reliably perform the required checks.
- Distinguish fast dev verification (`uv run tools/check.py`, or the matching
  headless CTest preset) from full handback verification (`--sanitizers`,
  `--integration`, `--coverage`, or `--full`). Use the headless presets for
  solver timestep checks and the sanitizer preset when changing indexing,
  storage, or memory ownership.
- Follow the root `.clang-format` and its pinned clang-format 19.1.7.
  Format C++ with `uv run tools/format.py` before committing and verify with
  `uv run tools/format.py --check`. Keep broad formatting changes separate
  from functional changes. Exclude generated and third-party code.
- Run `uv run tools/coverage.py` for line and branch coverage, including MPI
  and the viewer. Use gaps to guide relevant tests. Coverage is diagnostic
  and has no numeric gate. Preserve checks and tolerances regardless of the
  coverage score. Report incomplete checks with the specific blocker and
  affected scope. Claim full coverage only after the full check completes.

## References

- [C++ Core Guidelines](https://isocpp.github.io/CppCoreGuidelines/CppCoreGuidelines)
- [Best Practices for Scientific Computing](https://doi.org/10.1371/journal.pbio.1001745)
- [Good Enough Practices in Scientific Computing](https://doi.org/10.1371/journal.pcbi.1005510)
