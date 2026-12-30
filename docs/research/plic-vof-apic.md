# Staged Plan: Conservative PLIC-VOF Free Surface for FLIP/APIC

## 1. Motivation & Problem Statement

The closed-tank 36 s APIC wave-packet study ([apic-wave.md](../verification/apic-wave.md))
established that Flowspan's monolithic MAC APIC solver is **not** stiff
($\omega\Delta t = 0.0397$, advective $\text{CFL} \le 0.022$, kinetic energy
decays monotonically) and does **not** need an implicit gravity-wave solver.
Instead, an exact discrete mechanical-energy replay showed that the drift is
uncompensated pressure work $W_{\text{mismatch}} = \sum_f (M_f - B_f)\,u_f^+ P_f$
caused by an inconsistent free surface:

- `cell_types` uses particle occupancy while `phi` uses a sphere union of
  radius $r = h$, placing $\phi_{\text{air}} = -0.171h < 0$ on flat pools and
  forcing all 864 coarse wet–air faces into the $\theta = 1.0$ fallback.
- Forcing `cell_types` to match `phi < 0` with $r = h$ (Probe 2) eliminated the
  fallback only by inflating wet volume by $108\text{ m}^3$, damping wave
  amplitude to $18\text{–}19\%$ RMS, erasing a $1\text{ m}$ ceiling air gap,
  breaking `WindWater` obstacle geometry, and causing $52\text{–}138\times$
  kinetic-energy growth under strong vorticity confinement.
- Direct inspection of MantaFlow (`tum-pbs/mantaflow`) confirmed that VFX
  particle level sets (`unionParticleLevelset`, $r \approx 0.8747h$) hit the
  same $\theta = 1.0$ clamping when $\phi_{\text{fluid}} < \phi_{\text{air}} < 0$
  and mask long-run volume/energy drift with non-conservative `adjustNumber`
  resampling and PIC damping.

## 2. Lessons Adopted from MantaFlow (and What to Avoid)

From inspecting MantaFlow's `source/plugin/pressure.cpp` and `flip02_surface.py`,
we explicitly **adopt** three robustness mechanisms:

1. **Pre-projection weighted face fill + post-projection air extension:** Fill
   unsupported faces needed by active stencils from weighted liquid neighbors
   before projection, and extend projected velocities into a narrow air band
   after projection (upgraded below to a **divergence-free** narrow-band
   extension).
2. **Explicit wall BC re-enforcement and degenerate-gradient guard:** Re-apply
   wall conditions before and after projection and guard near-zero $\phi$
   gradients explicitly.
3. **Grazing-cut conditioning check:** Monitor the $\theta_{\min}$ clamp
   explicitly; if a velocity-copying safeguard (`knReplaceClampedGhostFluidVels`)
   is ever needed at large timesteps, track its firing count and non-pressure
   work explicitly rather than silently breaking the work ledger (prefer a
   plain $\theta_{\min}$ clamp whenever stable).

We explicitly **do not adopt** MantaFlow's non-conservative `adjustNumber`
random particle spawning/deletion or un-reinitialized sphere-union `phi` as the
authoritative pressure surface.

## 3. Target Architecture (Standard Published Methods)

Keep **one authoritative solver** (`flip_core`) covering **both FLIP and APIC
transfer modes** with a single conservative **PLIC Volume-of-Fluid** surface
tracker (avoiding two divergent surface definitions inside one solver),
following published references:

- Sussman & Puckett (2000), *A Coupled Level Set and Volume-of-Fluid Method
  for Computing 3D and Axisymmetric Incompressible Two-Phase Flows* (JCP).
- Scardovelli & Zaleski (2000), *Analytical relations connecting linear
  interfaces and volume fractions in rectangular grids* (JCP — exact 3D PLIC
  plane-volume inversion).
- Weymouth & Yue (2010), *Conservative Volume-of-Fluid method for free-surface
  simulations on Cartesian-grids* (JCP — direction-split conservative VOF with
  dilation correction, CFL $\le 0.5$ per axis), or Owkes & Desjardins (2014)
  unsplit geometric fluxing.
- Schroeder, Zheng, & Teran (2022), *Local divergence-free polynomial
  interpolation on MAC grids* (JCP — volume-compatible marker advection).
- Ferstl, Ando, Wojtan, Westermann, & Thuerey (2016), *Narrow Band FLIP for
  Liquid Simulations* (reference comparison for grid-surface ↔ particle sync).

### Key Design Decisions (Resolved Before Coding)

1. **Wet-cell classification & ghost-fluid $\theta$:**
   - Classify a cell as `CellType::fluid` when its **reconstructed PLIC signed
     distance at the cell center is negative** ($\phi_{\text{PLIC}}(\mathbf{x}_c) < 0$),
     **not** by $F > F_{\min}$. (A cell with $F = 0.02$ has its center in air,
     which would break the ghost-fluid assumption $\phi_{\text{wet}} < 0$.)
   - Compute $\theta \in [\theta_{\min}, 1]$ directly from the intersection of
     the cell-center-to-center segment with the wet cell's reconstructed PLIC
     plane (rather than taking a ratio of $\phi$ from two different planes).
   - This guarantees sign consistency without volume inflation, preserves
     near-ceiling air gaps, and naturally leaves isolated sub-grid droplets
     ($F < 0.5$, center in air) without pressure cells.
2. **Authoritative ownership & $F \leftrightarrow$ marker drift policy:**
   - **$F$ (and its PLIC surface)** is authoritative for pressure geometry,
     total liquid volume accounting, and coupled interface geometry.
   - **Markers** are authoritative for APIC/FLIP momentum transport.
   - Because $F$ (geometric face fluxes) and markers (RK4 advection) use
     different integrators, track and report $\|F - V_{\text{markers}}\|_1$ per
     cell and the fraction of markers in $F = 0$ cells over the full 36 s runs.
   - Any particle-to-$F$ resynchronization / resampling policy (e.g., Narrow
     Band FLIP style) must conserve momentum and be approved before adding
     particle creation/deletion.
3. **VOF CFL & precision:**
   - Store $F$ in `float` or `double` (accumulate global volume sums in
     `double`) and substep geometric VOF advection inside a FLIP step whenever
     the face-velocity CFL (including the extended air band) exceeds the VOF
     method's limit ($\le 0.5$ per axis for Weymouth–Yue split VOF).
   - Count any clipping/redistribution explicitly in the $\Delta V / V_0$ gate.
4. **Normals, walls, and thin sheets:**
   - Apply $90^\circ$ ghost $F$ values at solid walls; use height functions
     where valid and fall back to Youngs / ELVIRA near walls and thin sheets.
   - Document that single-plane PLIC cannot represent two interfaces inside one
     cell (thin sheets $< 1\text{–}2h$ break up numerically).
   - Match MPI/seam halo width to the largest normal stencil (3 cells for
     height functions / ELVIRA).
5. **Divergence-free air extension BCs:**
   - State the outer narrow-band boundary condition explicitly (open Dirichlet
     $q = 0$ on outer air band, solid Neumann on walls).
   - Handle enclosed air pockets (such as a 1-cell ceiling gap) as pure-Neumann
     components with gauge projection and compatibility correction.
   - Require zero divergence in every cell with $F > 0$.
6. **Vorticity confinement (Fedkiw 2001):**
   - Require the full 2-cell stencil to be inside liquid and apply the
     confinement force only to interior wet–wet faces (never wet–air faces).
   - Document units of `vorticity_confinement` (`1/s` with `scale = strength * h`)
     and gate against the `confinement = 0` control.

### Target Timestep Stage Order (Non-Circular)

1. **Reconstruct from $F^n$ & classify cells:** Estimate normals $\mathbf{n}_i$,
   solve exact 3D PLIC offsets $\alpha_i$, evaluate cell-center $\phi_{\text{PLIC}}$,
   and set `cell_types` ($\phi_{\text{PLIC}} < 0$).
2. **P2G transfer & active-face fill:** Deposit FLIP/APIC momentum onto MAC
   faces; fill any active faces lacking direct marker support from weighted
   liquid neighbors.
3. **Body forces & wall BCs:** Apply gravity to active faces (and to all
   nonzero-weight faces for isolated ballistic droplets so corner markers get
   exact $-g\Delta t$), apply interior-only vorticity confinement, and enforce
   wall BCs.
4. **Uniform-density ghost-fluid projection:** Assemble and solve
   $D G_\Gamma q = D u^* / \Delta t$ using PLIC plane-intersection $\theta$,
   apply identical $\theta$ to the velocity update, and re-enforce wall BCs.
5. **Divergence-free air velocity extension:** Extrapolate projected velocities
   into the air narrow band and project that band to zero divergence with
   liquid-owned and wall faces held fixed (handling enclosed air pockets).
6. **G2P & coupled transport:**
   - Advance $F^n \to F^{n+1}$ conservatively via geometric PLIC face fluxes
     (substepping if face CFL exceeds the VOF limit).
   - Gather FLIP/APIC velocities (and affine gradients) from the extended field
     and advect markers with divergence-free MAC interpolation + box collision.

## 4. Coupling Integration Plan (Verified Across All Callers)

Before starting Stage 2.1, every coupling and multi-domain caller of
`flip::MacGrid` and `flip::Simulation` was audited so PLIC-VOF fits Flowspan's
composable coupling contracts without rework:

| Caller | Current `MacGrid` touchpoints | PLIC-VOF coupling contract |
| --- | --- | --- |
| `WindWaterSimulation` (`src/coupling/wind_water.cpp`) | Calls `Simulation::step()`; seeds `particles` directly in `seed_water_block()`; reads `cell_types == fluid` (LBM obstacles) and `phi >= -1.5h` (air drag) | Use `add_volume_fraction_block()` on seed; keep `reconstruct_plic` populating `cell_types` ($\phi < 0$) and narrow-band `phi` in meters ($\le -3h$ deep interior, $+3h$ deep air) so LBM obstacles and surface drag work unchanged |
| `WindWaterfallSimulation` (`src/coupling/wind_water.cpp`) | Delegates to `ChimeraSimulation`; reads `cell_types` (nested LBM obstacles & spray `has_adjacent_air`) and `phi >= -1.5h` (air drag) | Same coherent `cell_types` + narrow-band `phi` contract; funnel/source inflow updates `volume_fraction` alongside markers |
| `FlipSurfaceAdapter` (`src/coupling/adapters.cpp`) | Reads `cell_types == fluid` (`ObstacleSample`) and `phi >= -1.5h` (`ForceQuery`) | Solver-agnostic `WorldCoupler` / `LbmFieldAdapter` interfaces require **zero** API changes when `cell_types` and narrow-band `phi` come from PLIC |
| `LocalDomain` / `halo.cpp` / `seam_projection.cpp` (`src/flip/split/`) | Assembles stages directly; `halo = 2` (`geometry.hpp:9`); exchanges `cell_types` + `phi` in `halo.cpp`; calls `ghost_fluid_theta(own_phi, other_phi)` in `seam_projection.cpp` | `halo = 2` already covers 3×3×3 Youngs normals (1-cell stencil) + 1-cell VOF flux stencil; Stage 2.4a adds `volume_fraction` to `halo.cpp` and flux-owned seam $Q_f$ exchange; narrow-band `phi` keeps `seam_projection.cpp` consistent |
| `MultirateSimulation` (`src/flip/split/multirate.cpp`) | Assembles stages directly; `copy_prepared_grid()` manually copies `velocity`, `previous`, `weight`, `cell_types`, `phi` | Add `volume_fraction` to `copy_prepared_grid()` so rejected-window replay never silently drops $F$; accumulate seam flux $Q_f$ over multirate windows in Stage 2.4a |
| `ChimeraSimulation` & `ChimeraPeer` (`src/flip/chimera*.{hpp,cpp}`) | Assembles stages in `run_chimera_substep()`; manual `DomainSnapshot` / `Snapshot` structs omit `phi`/`weight`; exchanges 1-face fringe `velocity`/`pressure` + markers | Add `volume_fraction` to snapshot structs when wired in; Stage 2.4b addresses rotated/nested fringe $F$ transfer (conservative remap vs. interpolation with measured volume error) |
| `sim_sync` (`include/sync/`) | `CoupledWindows` deep-copies `State` by value; `Stage` enum has 6 transport stages | `CoupledWindows` copies new `MacGrid` vectors automatically; `halo.cpp` can piggyback $F$ on `Stage::velocity` or add an explicit `Stage::volume_fraction` tag in pure transport |

### Design Rules Locked In Before Stage 2.1

1. **Coherent narrow-band `phi` in meters:** `reconstruct_plic` always
   populates `grid.phi` in meters (`phi_PLIC * h` in mixed cells, narrow-band
   signed distance clamped to $[-3h, +3h]$ in full/empty neighbors) and
   `grid.cell_types` ($\phi < 0$) so `WindWater`, `FlipSurfaceAdapter`,
   `Spray`, and `seam_projection.cpp` all consume one consistent surface.
2. **Composable stage functions from day one:** Implement PLIC reconstruction,
   initialization (`box`, `height_fn`, additive block), advection, and
   extension as standalone `flip_core` functions (`include/flip/plic.hpp`,
   `src/flip/step_stages.hpp`) — never buried inside `Simulation::step()`.
3. **Zero silent snapshot drops:** Whenever `volume_fraction` is added to
   `MacGrid`, keep `copy_prepared_grid` and Chimera snapshot helpers in sync.

## 5. Staged Implementation & Verification Milestones

Each stage must pass its isolated reference checks before starting the next.

### Pre-Stage 2.0 *(Complete)*
- **Sparse free-fall gravity fix:** Updated `Simulation::apply_gravity` to apply
  body acceleration to nonzero-weight interior faces as well as wet-adjacent
  faces (matching `chimera_internal.hpp`), so isolated markers at cell corners
  and all subcell offsets receive exact `-g·dt` free fall. Documented
  `vorticity_confinement` units (`1/s`) in `include/flip/simulation.hpp`.

### Stage 2.1 — Exact 3D PLIC Geometry & Subcell Hydrostatic Pressure
- **Scope:** Implement analytic 3D PLIC inversion and forward volume evaluation
  (Scardovelli & Zaleski 2000), wall-aware normal estimation, derived
  $\phi_{\text{PLIC}}$ and plane-intersection $\theta$, and `F` storage on
  `MacGrid` (consistent with `Scenario` and wave initializers). Use
  dimensionless $h$-scaled distance math over the solver's stated supported
  spacing range.
- **Verification gates:**
  - Round-trip 3D PLIC volume $\leftrightarrow \alpha$ error $\le 10^{-12}$ in
    `double` (few ULPs in `float`), including degenerate axis-aligned normals,
    near-zero normal components, and $F \to 0^+, 1^-$.
  - Exact hydrostatic pressure $q = g(H - y)$ and rest ($< 10^{-4}\text{ m/s}$)
    swept across ~11 subcell surface heights (including $H$ at cell center
    $\phi = 0$ and grazing $\theta \to \theta_{\min}$), unequal marker support,
    rotated gravity, and the near-ceiling 3 m / 4 m pool (preserving the 1 m
    air gap and exact $2.5g$ bottom pressure).
  - Wet-cell + $\theta$-cut volume matches initial block volume within
    $\frac{1}{2} h A_{\text{surface}}$.

### Stage 2.2 — Conservative Geometric VOF Advection, Divergence-Free Extension & Rollback
- **Scope:** Implement conservative geometric PLIC advection for $F$ (with
  substepping when face CFL exceeds the VOF limit), narrow-band divergence-free
  air velocity extension (including enclosed air pockets), and include $F$ in
  trial-state snapshot/restore and bitwise-identical replay (PLIC planes remain
  derived deterministically from $F$).
- **Verification gates:**
  - Total liquid volume conservation $\Delta V / V_0 < 10^{-6}$ (summed in
    `double`, including any clipping) on rigid translation, 3D Zalesak-style
    rotation, and sloshing.
  - Zero divergence in every cell with $F > 0$ and across the extended air band
    (including the enclosed 1-cell ceiling pocket), with walls preserved.
  - Bitwise-identical rejected-window rollback/replay with evolving $F$.

### Stage 2.3 — Shared FLIP/APIC Integration, Wave Convergence & Confinement
- **Scope:** Factor reconstruct / classify / flux / extension stages into shared
  helpers (`step_stages.hpp`) and wire them into `Simulation::step` for both
  FLIP and APIC (with divergence-free marker advection and interior-only
  vorticity confinement).
- **Verification gates:**
  - All three 36 s `flip_packet_study` APIC packets pass
    `tools/coupling_survey.py --require-packet-bounds` (`<= 0.6 m/s`,
    `<= 4×` initial wave energy) with $\Delta V / V_0 < 10^{-6}$ and reported
    $F \leftrightarrow$ marker drift metric.
  - Volume-consistent linear/Airy wave packet check demonstrating converging
    amplitude and phase against $\omega^2 = g k \tanh(k d)$ and decreasing
    $W_{\text{mismatch}} / E_{\text{wave}}$ from coarse to fine.
  - Sparse corner/offset droplet translation (`= 1.0`) and free fall (`= -g·dt`)
    pass; zero-gravity block impact with `vorticity_confinement = 0, 2, 10` at
    CFL `0.95` and `0.225` stays bounded against the `confinement = 0` control.
  - Remove `continue-on-error: true` from `numerical-acceptance` in
    `.github/workflows/ci.yml`.

### Stage 2.4a — WindWater & Aligned Split / Multirate / MPI Integration
- **Scope:** Share the `step_stages.hpp` PLIC-VOF stages with
  `WindWaterSimulation` (explicitly defining binary $\phi < 0$ vs. partial $F$
  obstacle mapping, gated to match the flat-pool baseline mask) and aligned
  split/multirate/MPI domains using **flux-owned seam exchange** ($Q_f$
  accumulated over multirate windows) plus 3-cell $F$ halos for normals.
- **Verification gates:**
  - Full `uv run tools/check.py --full` (`headless-debug`, `headless-release`,
    `sanitizers`, `integration` with MPI + viewer) and `uv run tools/coverage.py`.
  - Exact seam volume conservation across split and multirate MPI windows.

### Stage 2.4b — Rotated & Nested Chimera Integration *(Separate Scope Decision)*
- **Scope:** Decide between conservative polyhedral $F$ remapping vs.
  interpolation with measured volume error for rotated/nested Chimera fringes,
  then verify hydrostatic rest and wave propagation across rotated/nested
  Chimera (in-process and MPI).

#### Stage 2.4 review verification

- An 8³ split tank with a 2 m/s liquid block and a 0.08 s window lost
  2.00% of its volume at 1:2 time stepping. Both sides now choose one
  substep schedule and refresh their two-cell fraction halos before each
  sweep. Relative volume drift is `1.55e-8`, with peak projected divergence
  `8.58e-6 s⁻¹`. Equal-step split uses the same CFL rule and one forced PLIC
  sweep per halo exchange.
- A fine 2:1 patch overlapping the interior of a 0.625 m-deep pool produced
  `0.946 m/s` after ten windows when the coarse grid had a hole in its
  fraction field. Restoring the full fraction field removed the coarse
  motion, while interpolation across air samples left a `0.026 m/s` fine
  speed. Interpolating wet pressure relative to the affine hydrostatic
  pressure reduced the peak face speed across both grids to `1.17e-6 m/s`
  over 12 windows in-process and in a separate two-rank MPI run. The filled
  1 m³ partial-overlap fixture measures exactly `1.0 m³` with 2×2×2 ownership
  quadrature.
- Open-fringe markers now deposit a bounded estimate of one eighth of a donor
  cell volume each, scaled by the donor-to-receiver cell volume ratio. This
  wets an abutting dry grid and lets the receiver advect its fraction field in
  the next window. The abutting fixture receives 144 markers and gains
  `0.03125 m³` in the first window. The donor keeps its PLIC volume in this
  estimate. A conservative donor-to-receiver geometric remap remains open.
