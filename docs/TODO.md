# Flowspan TODO

This document is the **authoritative work order** for Flowspan. Keep one
active track per branch and follow the project ethos and guardrails in
[AGENTS.md](../AGENTS.md).

---

## 0. Agent-Led Foundations & Verification Hygiene *(Active Track)*

Establish trustworthy CI, reproducible numerical acceptance cases, fast agent
orientation, and clean target boundaries before driving into new solvers.

### P0 — Trustworthy CI & Reproducible Acceptance
- [ ] Replace the six-suite Catch2 tag matrix in `.github/workflows/ci.yml`
  with complete preset-based CTest runs (`--no-tests=error`) across Headless
  Debug, Headless Release, Sanitizers, and MPI+Viewer Release (currently 38 of
  185 Catch2 cases and 9 wave CLI tests are omitted, and `UBSAN_OPTIONS` /
  `OMP_NUM_THREADS` preset settings are bypassed).
- [ ] Fix the `gcovr` `SuspiciousHitsError` at `src/lbm/nested.cpp:55` in
  `tools/coverage.py` (configure `-DFLIP_TEST_OMP_THREADS=1`, use an
  evidence-based suspicious-hit threshold if legitimate, upload coverage
  reports/diagnostics as CI artifacts).
- [ ] Restore the ordinary `flip_packet_study` benchmark and strict
  packet-bounds acceptance checker on `main` (without the retired
  closed-column fork) so the open APIC defect is reproducible from a clean
  checkout.

### P1 — Agent Orientation, Clean Boundaries & Testing Cleanup
- [ ] Add a compact (~40-line) **Repo Map, CMake Target Graph, and Fast
  Verification Commands** section to `AGENTS.md` so fresh chats do not rescan
  the codebase; make the model rule conditional on availability and clarify
  how the 2-probe budget is recorded.
- [ ] Complete `README.md` component navigation (add LBM, SPH, coupling,
  Chimera, benchmark, waterfall, Blender) and repair broken verification doc
  references.
- [ ] Add `tools/check.py` wrapping the exact same CMake presets used in CI
  (`default`, `--sanitizers`, `--integration`, `--coverage`, `--full`).
- [ ] Isolate the piston chamber projection (`include/flip/piston_projection.hpp`,
  `src/flip/piston_projection.cpp`, `MacGrid::project(dt, PistonBoundary, ...)`)
  out of the public FLIP API into a verification fixture while preserving the
  rejected-window/replay tests (`tests/sync/time_window.cpp`) and
  `docs/verification/piston.md`.
- [ ] Review and clean up unused/shim headers
  (`include/sim/interface_quantities.hpp`, `include/sim/time_window.hpp`).
- [ ] Decouple `src/coupling/CMakeLists.txt` (currently `PUBLIC`-linking all
  solvers) and add minimal compile/link contract smoke tests per target.

### P2 — Diagnostics, Structured Logging & Long-Term Testing
- [ ] **Adopt a standard C++ logging library** (e.g., `spdlog` or `quill`,
  optional/pinned via CMake) for structured, thread-safe, leveled logging
  across apps, coupling drivers, and CLI tools — keeping solver inner loops
  free of logging overhead.
- [ ] Redesign `sim::telemetry` (currently preserved on
  `feature/octree-and-telemetry`) with safe concurrent sink lifetime, portable
  tests, and a real diagnostic consumer before merging into `main`.
- [ ] Expand thread-count determinism (1/2/4 threads), conservation, replay,
  and application-level smoke tests (including Blender export checks).
- [ ] Add a separate durable numerical acceptance job so known long-run
  defects stay visible without slowing down fast unit CI.

---

## 1. Bounded APIC Free-Surface Check *(Standard Methods Only)*

- Under the Standard-Method-First Gate and 2-probe budget in
  [AGENTS.md](../AGENTS.md), compare Flowspan's standard MAC APIC stage
  sequence against published references (e.g., MantaFlow velocity
  extrapolation, particle maintenance, and standard ghost-fluid safeguards) on
  flat-pool hydrostatic rest and the three 36-second wave packets.
- Do not add custom Lagrangian shape vectors or unpublished persistent marker
  state without explicit user approval.

---

## 2. Core Solver: FFT Spectral Ocean (`ocean_core`)

- Add linear finite-depth JONSWAP spectral wave evaluation on periodic FFT
  cascades as a standalone, reusable core solver (`ocean_core`) exposing
  elevation, slope, orbital velocity, and depth-mean velocity.
- Verify independently of any scene, beach profile, or viewer.

---

## 3. Reusable Ocean–FLIP Coupling & Lighthouse Benchmark

Lighthouse is the next benchmark scene, composed strictly from reusable core
solvers (zero scene-specific custom solvers or monolithic runtime wrappers).

- **Reusable Ocean–FLIP coupling contract (decoupled CMake target):**
  - Characteristic / radiation open-boundary pressure condition so returning
    waves exit the FLIP domain without reflecting off a prescribed-velocity
    wall.
  - Conservative wave-inlet marker exchange with smooth sub-cell seeding
    (avoiding radical-inverse allocation discontinuities).
  - Explicit reciprocal mass, momentum, and pressure-work accounting verified
    with hydrostatic rest and wave-return checks.
- **Compose Lighthouse from standard solvers:**
  - Wire `ocean_core` + `flip_core` + `coupling::WindWater` (`lbm_core`) +
    `spray_core` + `sph_core` through their public contracts without
    re-introducing bespoke `coastal_effects`, `coastal_trace`, or scene-only
    shallow-water wrappers, and without punching scene-specific overloads into
    core solver APIs.

---

## 4. Core Coupling Roadmap Milestones

See [coupling-roadmap.md](research/coupling-roadmap.md) for acceptance criteria:

- **F1b:** Two-host MPI verification of the equal-step split tank.
- **F2 (MPI):** Multi-rank verification of multirate time windows and replay.
- **F3:** 2:1 nonmatching grid coupling.
- **F4:** Bidirectional coupling of a second fluid method on the wave tank.
- **LBM:** Driver parity beyond shared collision and moving-wall kernels.

---

## 5. Performance: Sparse Brick Octree *(Preserved on `feature/octree-and-telemetry`)*

- `include/sim/sparse_octree.hpp` (`ActiveBrickMask` and `SparseBrickOctree`)
  and `tests/sim/sparse_octree.cpp` are preserved cleanly on branch
  `feature/octree-and-telemetry` using plain `std::vector` (with `sim::Buffer`
  removed).
- Re-introduce into `main` on its own focused branch once numerical baselines
  are locked in and profiling justifies it, with like-for-like performance and
  accuracy benchmarks.
