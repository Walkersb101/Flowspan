# Flowspan TODO

This backlog tracks planned capabilities and preserved feature branches that
are intentionally kept out of `main` until they can be added cleanly under the
project ethos in [AGENTS.md](../AGENTS.md).

## 1. Core Solver: FFT Spectral Ocean + Reusable Couplings (Lighthouse Benchmark)

Lighthouse is the next benchmark scene, composed strictly from reusable core
solvers (zero scene-specific custom solvers or monolithic runtime wrappers).

- **Add FFT Spectral Ocean as a core solver (`ocean_core`):**
  - Linear finite-depth JONSWAP spectral wave field on periodic FFT cascades
    exposing elevation, slope, orbital velocity, and depth-mean velocity.
  - Keep it standalone and independent of any scene, beach profile, or viewer.
- **Add reusable Ocean–FLIP coupling contracts (decoupled CMake target):**
  - Characteristic / radiation open-boundary pressure condition so returning
    waves leave the FLIP domain without reflecting off a prescribed-velocity
    wall.
  - Conservative wave-inlet marker exchange with smooth sub-cell seeding
    (avoiding radical-inverse allocation discontinuities).
  - Explicit reciprocal mass, momentum, and pressure-work accounting across
    the coupling seam, verified with hydrostatic rest and wave-return checks.
- **Compose the Lighthouse benchmark from standard solvers:**
  - Wire `ocean_core` + `flip_core` + `coupling::WindWater` (`lbm_core`) +
    `spray` + `sph_core` through their public contracts — do not re-introduce
    bespoke `coastal_effects`, `coastal_trace`, or scene-only shallow-water
    wrappers, and do not punch scene-specific overloads into core solver APIs.

## 2. Performance: Sparse Brick Octree (Preserved on `feature/octree-and-telemetry`)

- `include/sim/sparse_octree.hpp` (`ActiveBrickMask` and `SparseBrickOctree`)
  and `tests/sim/sparse_octree.cpp` are preserved cleanly on branch
  `feature/octree-and-telemetry` using plain `std::vector` (with `sim::Buffer`
  removed).
- Re-introduce into `main` on its own focused branch once core numerical
  baselines are locked in, with like-for-like performance and accuracy
  benchmarks.

## 3. Observability: Hookable Telemetry (Preserved on `feature/octree-and-telemetry`)

- `include/sim/telemetry.hpp` (`TelemetrySink`, `JsonlTelemetrySink`,
  `ScopedTelemetrySink`, `sample_process_snapshot`) and
  `tests/sim/telemetry.cpp` are preserved on branch
  `feature/octree-and-telemetry`.
- Re-introduce on a focused branch when profiling large runs, keeping solver
  hot loops zero-overhead when no sink is active.

## 4. Core Coupling Roadmap Milestones

See [coupling-roadmap.md](research/coupling-roadmap.md) for acceptance criteria:

- **F1b:** Two-host MPI verification of the equal-step split tank.
- **F2 (MPI):** Multi-rank verification of multirate time windows and replay.
- **F3:** 2:1 nonmatching grid coupling.
- **F4:** Bidirectional coupling of a second fluid method on the wave tank.
- **LBM:** Driver parity beyond shared collision and moving-wall kernels.

## 5. Bounded APIC Free-Surface Check (Standard Methods Only)

- Under the Standard-Method-First Gate and 2-probe budget in
  [AGENTS.md](../AGENTS.md), compare Flowspan's standard MAC APIC sequence
  against published references (e.g., MantaFlow velocity extrapolation,
  particle maintenance, and ghost-fluid safeguards) on the flat-pool rest and
  36-second wave-packet cases.
- Do not add custom Lagrangian shape vectors or unpublished persistent marker
  state without explicit approval.
