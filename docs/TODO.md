# Flowspan TODO

This document is the **authoritative work order** for Flowspan. Keep one
active track per branch and follow the project ethos and guardrails in
[AGENTS.md](../AGENTS.md).

---

## 0. Agent-Led Foundations & Verification Hygiene *(Complete)*

### P0 — Trustworthy CI & Reproducible Acceptance *(Complete)*
- [x] Replace the six-suite Catch2 tag matrix in `.github/workflows/ci.yml`
  with complete preset-based CTest runs (`--no-tests=error`) across Headless
  Debug, Headless Release, Sanitizers, and MPI+Viewer Release.
- [x] Fix the `gcovr` `SuspiciousHitsError` at `src/lbm/nested.cpp:55` in
  `tools/coverage.py` (configured `-DFLIP_TEST_OMP_THREADS=1`, switched to
  `--gcov-suspicious-hits-threshold=0` to preserve legitimate counts, uploaded
  all HTML/CSS/JS coverage pages and JSON summary as CI artifacts).
- [x] Restore the ordinary `flip_packet_study` benchmark and strict all-probe
  packet-bounds acceptance checker (`tools/coupling_survey.py` + 10 unittests)
  on `main` without the retired closed-column fork.

### P1 — Agent Orientation, Clean Boundaries & Testing Cleanup *(Complete)*
- [x] Add a compact **Repo Map, CMake Target Graph, and Fast Verification
  Commands** section to `AGENTS.md`; make the model rule conditional on
  availability and clarify operational 2-probe budget tracking.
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
  and add standalone compile/link contract smoke tests for all 9 targets under
  `tests/contracts/`.

### P2 — Diagnostics, Structured Logging & Long-Term Testing *(Complete)*
- [x] Adopt `spdlog >= 1.12` (header-only `v1.15.1` FetchContent fallback) via
  `include/sim/log.hpp` (`FLOWSPAN_LOG_*` macros, `Release` compile-time level
  `INFO` / non-Release `TRACE`, thread-safe leveled logging, `tests/sim/log.cpp`).
- [x] Redesign `sim::telemetry` (`include/sim/telemetry.hpp`) with compile-time
  opt-out (`FLIP_ENABLE_TELEMETRY=OFF`), single atomic-bool disabled fast path,
  stack-backed `std::shared_ptr` sink lifetime (unlocking before sink
  destruction), portable `sample_process_snapshot()`, ASan/UBSan concurrency
  tests, and `--telemetry` integration in `flip_headless`.
- [x] Expand 1/2/4-thread FLIP & APIC determinism tests crossing both 65,536
  OpenMP thresholds (`tests/flip/parallel.cpp`), `flip_headless` CLI + JSONL
  smoke test, and Blender script syntax checks (`tests/apps/headless/`).
- [x] Split `.github/workflows/ci.yml` across GitHub-hosted runners (`format`,
  `headless-debug`, `headless-release`, plus `FLIP_ENABLE_TELEMETRY=OFF` smoke)
  and Rocinante (`sanitizers`, `integration`, `coverage` with 6 workers), and
  add a separate manual/weekly `numerical-acceptance` job for the 36-second
  APIC packet study.

---

## 1. Bounded APIC Free-Surface Check *(Next Up — 2-Probe Budget, Standard Methods Only)*

- **Current `main` baseline** ([apic-wave.md](verification/apic-wave.md)):
  `0.50 m / 25.0 ms` fails at `9.90 s` (`7.116×`), `0.50 m / 12.5 ms` fails at
  `10.55 s` (`9.119×`), and `0.25 m / 12.5 ms` passes (`1.556×`) against the
  `0.6 m/s` speed and `4×` initial wave-energy limits.
- **Remaining autonomous probe budget:** `2 / 2` (record each hypothesis,
  measured outcome, and remaining budget in [apic-wave.md](verification/apic-wave.md)).
- Under the Standard-Method-First Gate in [AGENTS.md](../AGENTS.md), compare
  Flowspan's standard MAC APIC stage sequence against published references
  (e.g., MantaFlow velocity extrapolation, particle maintenance, and standard
  ghost-fluid safeguards) on flat-pool rest, unequal-support rest, and all
  three 36-second wave packets.
- Keep stability regressions distinct from wave amplitude/phase convergence
  (which requires a volume-consistent launch and an independent linear/Airy
  reference).
- Once all three production cases pass, remove `continue-on-error: true` from
  the `numerical-acceptance` bounds step in `.github/workflows/ci.yml`.
- Do not add custom Lagrangian shape vectors or unpublished persistent marker
  state without explicit user approval.

---

## 2. F1b — Two-Host Equal-Step MPI

See [coupling-roadmap.md](research/coupling-roadmap.md) for acceptance criteria.
- Repeat the verified local two-rank equal-step split tank with one rank per
  host, holding solver, grid, and timestep fixed.
- *(Can proceed independently if Step 1 hits its 2-probe cap.)*

---

## 3. F2 — Multirate MPI & Replay

- Extend the verified in-process multirate FLIP implementation to two MPI
  ranks.
- Force window rejection after a marker crossing and verify replay reproduces
  a clean run (clocks, ownership, integrated fluxes/impulses).

---

## 4. F3 — 2:1 Nonmatching Grid Coupling

- Couple a 2:1 coarse/fine FLIP–FLIP join at a common step.
- Verify constant-field preservation, signed flux balance, momentum and
  pressure-work accounting, and bidirectional wave return against uniform
  coarse and fine references.

---

## 5. Core Solver: FFT Spectral Ocean (`ocean_core`)

- Add linear finite-depth wave evaluation as a standalone, reusable core solver
  (`ocean_core`) with zero scene or viewer coupling.
- Verify a single finite-depth analytical mode first, then seeded JONSWAP FFT
  cascades (elevation, slope, orbital velocity, depth-mean velocity, energy).

---

## 6. Reusable Ocean–FLIP Coupling Contract *(3 Staged Gates)*

Build as a decoupled CMake target using F1c SI interface conventions
([interface-quantities.md](methods/interface-quantities.md)), verified in three
independent stages on a small headless tank:

1. **Radiation / open-boundary non-reflection:** characteristic pressure BC so
   returning waves exit FLIP cleanly without reflecting off a prescribed wall.
2. **Conservative wave-inlet marker transport:** smooth sub-cell seeding
   (avoiding radical-inverse allocation discontinuities) with exact volume/mass
   accounting.
3. **Reciprocal exchange & replay:** mass, momentum, and pressure-work budgets
   under hydrostatic rest, wave return, and rejected-window replay.

---

## 7. F4 — Bidirectional Heterogeneous Wave Tank

- Couple a second fluid/wave solver bidirectionally on the returning-wave tank
  without exposing internal arrays.
- Reuse the Ocean–FLIP fixture only if the ocean side demonstrates a verified
  reciprocal response to returning waves; otherwise select a responsive second
  fluid method.

---

## 8. LBM Driver Parity *(Scoped to Active Callers)*

- Verify parity across the LBM driver modes actually used by `WindWater` (and
  Lighthouse), with explicit shared fixtures and measurable tolerances.

---

## 9. Lighthouse Benchmark Composition

- Assemble Lighthouse strictly from verified public solver contracts
  (`ocean_core` + `flip_core` + `coupling::WindWater`/`lbm_core` + `spray_core`
  + `sph_core`) — zero scene-specific custom solvers or monolithic runtime
  wrappers, and no scene-specific overloads in core solver APIs.
- Establish an accepted headless baseline with component-by-component
  activation and conservation diagnostics before Blender presentation work.

---

## 10. P3 — Config-Driven Tooling & Opt-In Machine-Readable Reports

- Move hardcoded paths, object lists, thresholds, and build-target assumptions
  out of `tools/` scripts (such as `tools/simd_audit.py`, `tools/coverage.py`,
  and `tools/check.py`) into simple, obvious declarative config files (per-tool,
  or shared where multiple tools naturally read the same settings; keep CMake
  presets as the source of truth for build configurations).
- Standardize an opt-in machine-readable flag (e.g., `--json`, keeping clear
  human-readable output as the default) across `tools/` scripts where automated
  consumers benefit.

---

## 11. Performance: Sparse Brick Octree *(Preserved on `feature/octree-and-telemetry`)*

- `include/sim/sparse_octree.hpp` (`ActiveBrickMask` and `SparseBrickOctree`)
  and `tests/sim/sparse_octree.cpp` are preserved cleanly on branch
  `feature/octree-and-telemetry` using plain `std::vector` (with `sim::Buffer`
  removed).
- Re-introduce into `main` on its own focused branch only after numerical
  baselines are locked in and profiling proves a real storage/runtime
  bottleneck, with like-for-like performance and accuracy benchmarks.
