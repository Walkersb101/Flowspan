# Flowspan TODO

This document is the **authoritative work order** for Flowspan. Keep one
active track per branch and follow the project ethos and guardrails in
[AGENTS.md](../AGENTS.md).

---

## 0. Agent-Led Foundations & Verification Hygiene *(Active Track)*

Establish trustworthy CI, reproducible numerical acceptance cases, fast agent
orientation, and clean target boundaries before driving into new solvers.

### P0 — Trustworthy CI & Reproducible Acceptance *(Complete)*
- [x] Replace the six-suite Catch2 tag matrix in `.github/workflows/ci.yml`
  with complete preset-based CTest runs (`--no-tests=error`) across Headless
  Debug, Headless Release, Sanitizers, and MPI+Viewer Release.
- [x] Fix the `gcovr` `SuspiciousHitsError` at `src/lbm/nested.cpp:55` in
  `tools/coverage.py` (configured `-DFLIP_TEST_OMP_THREADS=1`, added
  `--gcov-ignore-parse-errors=suspicious_hits.warn_once_per_file`, uploaded
  coverage reports as CI artifacts).
- [x] Restore the ordinary `flip_packet_study` benchmark and strict
  packet-bounds acceptance checker (`tools/coupling_survey.py` + unittest) on
  `main` without the retired closed-column fork.

### P1 — Agent Orientation, Clean Boundaries & Testing Cleanup *(Complete)*
- [x] Add a compact (~45-line) **Repo Map, CMake Target Graph, and Fast
  Verification Commands** section to `AGENTS.md`; make the model rule
  conditional on availability and clarify operational 2-probe budget tracking.
- [x] Complete `README.md` component navigation (added LBM, SPH, coupling,
  Chimera, benchmark, waterfall, Blender) and repair broken verification doc
  references.
- [x] Add `tools/check.py` wrapping the exact same CMake presets used in CI
  (`default`, `--sanitizers`, `--integration`, `--coverage`, `--full`).
- [x] Isolate the piston chamber projection (`flip_piston_fixture`) out of the
  public `flip::MacGrid` API while preserving all piston and rejected-window
  replay tests (`tests/sync/time_window.cpp`) and `docs/verification/piston.md`.
- [x] Remove the unused `include/sim/time_window.hpp` forwarding shim (kept
  `include/sim/interface_quantities.hpp` with its F1c unit tests).
- [x] Decouple `src/coupling/CMakeLists.txt` (`sim_coupling_core`,
  `sim_coupling_adapters`, `sim_coupling_wind_water`, aggregate `sim_coupling`)
  and add minimal per-target compile/link contract smoke tests under
  `tests/contracts/`.

### P2 — Diagnostics, Structured Logging & Long-Term Testing *(Complete)*
- [x] **Adopt `spdlog >= 1.12`** (with `v1.15.1` FetchContent fallback,
  header-only) via `include/sim/log.hpp` (`FLOWSPAN_LOG_*` macros, Release
  compile-time level `INFO` / non-Release `TRACE`, thread-safe leveled logging,
  unit tests in `tests/sim/log.cpp`).
- [x] Redesign `sim::telemetry` (`include/sim/telemetry.hpp`) with compile-time
  opt-out (`FLIP_ENABLE_TELEMETRY=OFF`), single atomic-bool disabled fast path,
  mutex-protected `std::shared_ptr` concurrent sink lifetime, portable
  `sample_process_snapshot()`, concurrent ASan/UBSan tests, and `--telemetry`
  integration in `flip_headless`.
- [x] Expand 1/2/4-thread FLIP & APIC determinism tests
  (`tests/flip/parallel.cpp`), `flip_headless` CLI + JSONL smoke test, and
  Blender script syntax checks (`tests/apps/headless/`).
- [x] Split `.github/workflows/ci.yml` across GitHub-hosted runners (`format`,
  `headless-debug`, `headless-release`) and Rocinante (`sanitizers`,
  `integration`, `coverage` with 6 workers), and add a separate manual/weekly
  `numerical-acceptance` job for the 36-second APIC packet study.

### P3 — Config-Driven Tooling & Machine-Readable Reports *(Backlog)*
- [ ] Move hardcoded paths, object lists, thresholds, and build-target
  assumptions out of `tools/` scripts (such as `tools/simd_audit.py`,
  `tools/coverage.py`, and `tools/check.py`) into simple, obvious declarative
  config files (per-tool, or shared where multiple tools naturally read the
  same settings) so configuration is easy to find and edit in one place.
- [ ] Standardize an opt-in machine-readable flag (e.g., `--json`, keeping
  clear human-readable output as the default) across all `tools/` scripts so
  automated runs can generate compact, structured reports that agents can
  consume directly while humans still get readable summaries.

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
