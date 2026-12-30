# Flowspan TODO

This document is the **authoritative work order** for Flowspan, grouped by
dependency gate rather than one flat queue. Keep one active track per branch
and follow the project ethos and guardrails in [AGENTS.md](../AGENTS.md).

---

## Completed Foundations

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

*Verified coupling baselines:* F1, local two-rank F1b, F1c SI interface
quantities, and in-process F2 are verified on `main` — see
[coupling-roadmap.md](research/coupling-roadmap.md).

---

## Gate 1 — Core Solver Stability & Baselines

These establish stable, verified single-solver contracts and unblock
downstream coupling. `ocean_core` and LBM driver parity are independent of
PLIC-VOF and can run in parallel on separate branches.

### 1.1 Bounded APIC Free-Surface Check *(Complete — Conservative PLIC-VOF + APIC)*
- [x] Reproduced `main` baseline (`0.50 m / 25.0 ms` fails at `9.90 s` / `7.116×`,
  `0.50 m / 12.5 ms` fails at `10.55 s` / `9.119×`, `0.25 m / 12.5 ms` passes
  at `1.556×`), closed the exact discrete work budget (`W_mismatch` from
  `phi_air < 0` → `theta = 1.0` fallback), and audited MantaFlow's source
  ([apic-wave.md](verification/apic-wave.md)).
- [x] Added extreme-parameter APIC stress regressions (near-ceiling air gap vs.
  sealed box, sparse marker translation/free fall, zero-gravity strong
  vorticity confinement) and fixed sparse corner free-fall gravity.
- [x] Implemented Stages 2.1–2.3 of the conservative **PLIC-VOF + APIC** free
  surface ([plic-vof-apic.md](research/plic-vof-apic.md)): analytic 3D PLIC
  reconstruction, exact plane-intersection ghost-fluid $\theta$, conservative
  Weymouth–Yue VOF advection with expanding BFS redistribution, bounded air
  velocity extrapolation, narrow-band `phi` in `[-3h, +3h]`, `volume_fraction`
  snapshot sync, and 2-cell interior vorticity confinement.
- [x] Verified all three 36 s APIC packets pass speed and energy bounds
  (`0.170 m/s` / `0.656×` coarse, `0.170 m/s` / `0.648×` half-step,
  `0.182 m/s` / `0.076×` fine; `0` inconsistent faces; fine crest `0.15 s`
  early and coarse `~0.075 s` late vs. linearized Airy) and removed
  `continue-on-error: true` from `numerical-acceptance` in
  `.github/workflows/ci.yml`.
- [x] **Stage 2.4a aligned coupling integration:** Equal-step split (in-process
  and MPI) and local multirate APIC use shared PLIC subcycling with a two-cell
  fraction halo refreshed before each sweep. Regressions cover volume drift
  below `1e-5` at high CFL, split mode agreement, rollback, and all nine affine
  marker components through split and timed migration.
- [x] **Stage 2.4b Chimera integration:** Local and MPI Chimera preserve VOF
  in markerless grids and seed VOF in initially dry receivers on open-fringe
  handoff. A partial 2:1 overlap reports exactly `1.0 m³` for a filled box,
  and the nested hydrostatic pool stays below `1e-4 m/s` over 12 windows.
  The rotated ramp stays within its speed bound.
- [ ] **Conservative Chimera fringe remap:** The current handoff estimates
  receiver wetting from markers. A donor-to-receiver volume balance for
  moving liquid across nonmatching fringes remains open
  ([plic-vof-apic.md](research/plic-vof-apic.md#stage-24-review-verification)).

### 1.2 LBM Driver Parity *(Independent; Scoped to Active Callers)*
- [ ] Verify parity across the LBM driver modes actually used by `WindWater`
  (and Lighthouse), with explicit shared fixtures and measurable tolerances.

### 1.3 Core Solver: FFT Spectral Ocean (`ocean_core`) *(Independent)*
- [ ] Add linear finite-depth wave evaluation as a standalone, reusable core
  solver (`ocean_core`) with zero scene or viewer coupling.
- [ ] Verify a single finite-depth analytical mode first, then seeded JONSWAP
  FFT cascades (elevation, slope, orbital velocity, depth-mean velocity,
  energy).

---

## Gate 2 — Distributed & Nonmatching FLIP Coupling

See [coupling-roadmap.md](research/coupling-roadmap.md) for acceptance criteria.

### 2.1 F1b — Two-Host Equal-Step MPI *(Transport Only — Can Run Anytime)*
- [ ] Repeat the verified local two-rank equal-step split tank with one rank
  per host, holding solver, grid, and timestep fixed.

### 2.2 F2 — Multirate MPI & Replay *(After Gate 1.1 Stage 2.4a)*
- [ ] Extend the verified in-process multirate FLIP implementation to two MPI
  ranks (aligned with the PLIC-VOF `volume_fraction` halo/seam flux and
  snapshot contract).
- [ ] Force window rejection after a marker crossing and verify replay
  reproduces a clean run (clocks, ownership, integrated fluxes/impulses).

### 2.3 F3 — 2:1 Nonmatching Grid Coupling *(After Gate 1.1; Best After F2)*
- [ ] Couple a 2:1 coarse/fine FLIP–FLIP join at a common step.
- [ ] Verify constant-field preservation, signed flux balance, momentum and
  pressure-work accounting, and bidirectional wave return against uniform
  coarse and fine references.

---

## Gate 3 — Heterogeneous Coupling *(After Gates 1.1 & 1.3)*

### 3.1 Reusable Ocean–FLIP Coupling Contract *(3 Staged Gates)*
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

### 3.2 F4 — Bidirectional Heterogeneous Wave Tank
- [ ] Couple a second fluid/wave solver bidirectionally on the returning-wave
  tank without exposing internal arrays.
- [ ] Reuse the Ocean–FLIP fixture only if the ocean side demonstrates a
  verified reciprocal response to returning waves; otherwise select a
  responsive second fluid method.

---

## Gate 4 — Composition *(After Gates 1–3)*

### 4.1 Lighthouse Benchmark Composition
- [ ] Assemble Lighthouse strictly from verified public solver contracts
  (`ocean_core` + `flip_core` + `coupling::WindWater`/`lbm_core` + `spray_core`
  + `sph_core`) — zero scene-specific custom solvers or monolithic runtime
  wrappers, and no scene-specific overloads in core solver APIs.
- [ ] Establish an accepted headless baseline with component-by-component
  activation and conservation diagnostics before Blender presentation work.

---

## Opportunistic / Anytime Maintenance *(Separate Clean Branch)*

### P3 — Config-Driven Tooling & Opt-In Machine-Readable Reports
- [ ] Move hardcoded paths, object lists, thresholds, and build-target
  assumptions out of `tools/` scripts (such as `tools/simd_audit.py`,
  `tools/coverage.py`, and `tools/check.py`) into simple, obvious declarative
  config files (per-tool, or shared where multiple tools naturally read the same
  settings; keep CMake presets as the source of truth for build
  configurations).
- [ ] Standardize an opt-in machine-readable flag (e.g., `--json`, keeping
  clear human-readable output as the default) across `tools/` scripts where
  automated consumers benefit (`tools/coupling_survey.py` already supports
  `--json`).

---

## Deferred / Triggered Only *(Not in Active Queue)*

- **Performance: Sparse Brick Octree** *(preserved on
  `feature/octree-and-telemetry`)* — `include/sim/sparse_octree.hpp`
  (`ActiveBrickMask` and `SparseBrickOctree`) and `tests/sim/sparse_octree.cpp`
  using plain `std::vector` (with `sim::Buffer` removed). Re-introduce on its
  own focused branch only after numerical baselines are locked in and
  profiling proves a real storage/runtime bottleneck, with like-for-like
  performance and accuracy benchmarks.
- **Background research studies** — preCICE comparison, spatial mapping
  fixtures, GPU/DLPack evaluation, HDF5/openPMD restart, and 1D fluid–solid
  coupling remain deferred in [priorities.md](research/priorities.md).
