# APIC instability in a monolithic wave tank

The outgoing packet from the coupling survey (`coupling-survey.md`, not present
on `main`) also fails in a closed, monolithic FLIP tank. There is no shelf, prescribed
inlet, relaxation zone or marker exchange during the timestep. The tank
spans x = −96 to 120 m, with 2 m water depth, 1 m span, 16 m carrier
wavelength and 7.5 cm initial carrier amplitude. The launch is identical
between APIC and PIC on each grid. The controls ran for 14 s using the
uncommitted solver over base 03fc088. This interval ends before an outer
wall can return the packet to the probes. PIC uses the FLIP path with
zero FLIP blend.

| Closed-tank configuration | First failure of the speed or energy bound (s) | Peak speed over 14 s (m/s) |
| --- | ---: | ---: |
| PIC, 0.5 m cells, 25 ms step | Pass | 0.170 |
| APIC, 0.5 m cells, 25 ms step | 7.375 | 1.413 |
| APIC, 0.5 m cells, 12.5 ms step | 7.675 | 0.934 |
| APIC, 0.25 m cells, 12.5 ms step | 2.763 | 2.261 |

The bound is 0.6 m/s peak speed and a maximum absolute change in mechanical
energy of four times the initial wave-energy scale. The latter combines
initial particle kinetic energy with the potential-energy estimate from the
prescribed surface displacement. It is deliberately generous. The recorded
mechanical energy is relative to a still-water datum and per unit density.
The coarse APIC value moved from +2.24 to −20.60 m⁵/s² while peak speed
increased. PIC ended at +1.98 m⁵/s². Both run paths passed their initial
short hydrostatic rest check. The existing eight APIC-tagged tests passed,
so they do not cover this driven-wave failure.

## A hydrostatic defect in the pressure step

Two adjacent wet cells with a flat surface receive the same vertical
gravity impulse. Interior horizontal face mass is 8. Change only the
deposited top face masses from 8 and 8 to 8 and 6. The pressure stencil
treats that sampling difference as a difference in inertia. The horizontal
face then acquires 0.01635 m/s, and the two top faces acquire equal and
opposite vertical speeds. The maximum pressure solve residual is
5.6 × 10⁻¹⁷ in the solver's scaled units. The projected flux has small
divergence and fails hydrostatic rest.

For gravity impulse magnitude G = g Δt, wet-to-air fraction θ = 0.5,
horizontal mass mX and vertical masses mL and mR, eliminating the two
pressures from the zero-divergence equations yields

```
u = G θ (mL − mR) / [mX + θ (mL + mR)].
```

With Δt = 0.025 s and g = 9.81 m/s², this predicts 0.01635 m/s
independently of the pressure implementation. Equalising the effective
pressure masses gives zero velocity, including when the deposited masses
still differ. This isolates a defect in the shared projected gravity
update. The manufactured defect requires neither APIC affine transfer
nor marker motion.

## What the controls establish

With APIC and particle positions frozen, production gravity and projection
still produced 2.098 m/s over 14 s. Removing gravity after the rest
initialization kept the same frozen transfer and projection cycle below
its initial 0.171 m/s. Freezing positions is a diagnostic intervention that
changes the evolving free surface. It establishes that marker motion is
unnecessary for growth in this control. Clearing affine state on actual
box contact produced identical results to the moving baseline in this run.

Using uniform pressure face mass in the frozen APIC experiment kept speed
below 0.171 m/s with gravity active. In the moving APIC experiment, the same
replacement reduced the 14 s peak to 0.435 m/s, yet the energy bound still
failed at 9.9 s. Changing only the wet-to-air pressure distance to the
midpoint worsened the moving result to 2.390 m/s. The hydrostatic imbalance
is a concrete forcing mechanism, and equalising face mass alone has not
validated the moving solver. Carrying affine state, deposition as the
surface moves, and the free-surface projection still need a matched energy
accounting before selecting a production change.

## Production fix and 36-second check

APIC now uses the same liquid density at each pressure face, with the
existing wet–air distances in the tank without voxel walls. The unequal-support
regression duplicated the markers in half of a 2 m-deep pool. It failed at
0.03628 m/s with the deposited pressure metric and passes the 0.0001 m/s
limit with uniform density. In the historical RT0 study below, the solver
also advected APIC markers with a cellwise reconstruction of the projected MAC
flux whose pointwise divergence in a cell equaled the projected discrete
divergence. That change bounded the energy drift in the original coarse run,
though its tangential velocity jumped across cell faces, so the wave
measurements also exercised transport through those discontinuities. On `main`,
APIC retains standard staggered trilinear MAC advection instead of RT0.

| Cell size (m) | Time step (ms) | Peak speed (m/s) | Peak energy change / initial wave energy | First bound failure (s) |
| ---: | ---: | ---: | ---: | ---: |
| 0.50 | 25.0 | 0.306 | 3.518 | Pass |
| 0.50 | 12.5 | 0.265 | 5.703 | 19.65 |
| 0.25 | 12.5 | 0.429 | 1.627 | Pass |

> **Current `main` baseline (standard trilinear MAC APIC, without RT0):**
> Running `flip_packet_study` for 36 s on `main` (which uses standard
> trilinear MAC APIC advection rather than the historical RT0 cellwise
> reconstruction above) measures:
>
> | Cell size (m) | Time step (ms) | Peak energy change / initial wave energy | First bound failure (s) |
> | ---: | ---: | ---: | ---: |
> | 0.50 | 25.0 | 7.116 | 9.90 |
> | 0.50 | 12.5 | 9.119 | 10.55 |
> | 0.25 | 12.5 | 1.556 | Pass |

The limits remain 0.6 m/s and four times the initial wave-energy scale.
In the historical RT0 table above, both grids passed at the same step-to-cell
ratio while the timestep-only check still failed; on `main` (standard trilinear
advection), both coarse runs currently fail while the fine run passes. The
original launch rounds the marker count in each
column. Its initial volume-derived crest is 0.000 m on the coarse grid
and 0.122 m on the fine grid for a prescribed 0.075 m crest. The bounds
therefore measure stability of those launches. A convergence claim for
wave amplitude or phase needs a common volume-consistent launch and an
independent reference. A manufactured volume-preserving initialization
restored a coarse crest of 0.0685 m. The half-step case still exceeded the
energy limit at 30.3125 s with that initialization, so launch aliasing
alone does not explain the timestep sensitivity.

At 0.5 m, splitting just the particle RK4 advection into two 12.5 ms
updates on the same projected grid kept the case within the energy limit
at 3.942 times the initial scale. Halving the full step also doubles the
particle transfers, wet-mask reconstruction and pressure solves. Those
stages remain candidates for the extra drift. In the failing full
half-step run, potential energy per unit density rose from 2.141 to
3.429 m⁵/s² while marker kinetic energy fell from 0.103 to 0.0063 m⁵/s².
The energy drift is an upward shift of the marker mass distribution.
Keeping the wet mask and signed-distance field for both half-steps of
each 25 ms interval cut the energy ratio from 5.703 to 4.269 and moved
the failure from 19.65 to 31.45 s. Holding only the signed-distance field
gave 5.739 and a failure at 19.1375 s. Both probes kept the particle
transfer and pressure solve at 12.5 ms. This implicates the occupancy
update in the sensitivity. The held geometry is a diagnostic and still
fails acceptance.

The diagnostics and experimental controls are under
`build/apic-study` and `build/apic-fix`. The prior failure times were
measured to 14 s. Reproduce the 36 s production runs from the repository
root with [flip_packet_study](../../apps/wave/packet_study.cpp).

```sh
cmake --build --preset headless-release --target flip_packet_study
mkdir -p build/apic-fix
for resolution in coarse half-step fine; do
  OMP_NUM_THREADS=4 build/headless-release/flip_packet_study "$resolution" apic reference \
    > "build/apic-fix/final-$resolution.csv"
done
python3 tools/coupling_survey.py --packet build/apic-fix/final-coarse.csv \
  --packet build/apic-fix/final-half-step.csv --packet build/apic-fix/final-fine.csv
```

## Historical column-surface experiment

The archived paired method tracked surface depth independently of particle
occupancy and used a continuous transport velocity after projection. The
pressure surface started at the prescribed packet elevation sampled at column
centres. Markers used the original launch and acceptance limits. The surface
and markers shared an air-side velocity extension for partially filled
layers with air at their centres. The experiment recorded surface volume,
surface potential energy and marker mechanical energy separately.

This experiment was removed from the production solver. It required a single
surface, a flat floor, closed walls and vertical gravity. The column depth and the marker count remain separate
representations. The general APIC and coupled ocean paths still use
marker-based geometry. The speed and energy bounds measure marker
stability. An independent wave reference is still needed to judge phase
and amplitude accuracy.

| Cell size (m) | Time step (ms) | Peak marker speed (m/s) | Peak marker-energy change / initial wave energy | 36 s bounds |
| ---: | ---: | ---: | ---: | --- |
| 0.50 | 25.0 | 0.170 | 0.614 | Pass |
| 0.50 | 12.5 | 0.170 | 0.608 | Pass |
| 0.25 | 12.5 | 0.182 | 0.104 | Pass |

The three runs show zero drift at the CSV's column-volume precision.
Initial column volumes were about 432.2182 m³, while the original marker
counts represent 432 m³ in the coarse tank. At the 10 m probe in the
25 ms coarse case, the column crest was 6.51 cm at 2.60 s and the
marker crest was 6.84 cm at 2.75 s. Both representations should be
compared against an independent reference before claiming convergence
in propagation.

The experimental source and build configuration are preserved under
`build/solver-consolidation/column-experiment.tar`. The corresponding
measurements are in `build/apic-fix/consistent-{coarse,half-step,fine}.csv`.
The experiment combined a column volume update, divergence-preserving air
velocity extension and a continuous transport spline. It changed both the
pressure geometry and marker transport, so its stability does not isolate
a fix for the ordinary APIC path.

## Active probe budget ledger

- **Reproduced baseline:** `main` at `7cfdaa5`, on the branch
  `fix/apic-free-surface`, using the headless Release preset on an Intel
  Core Ultra 7 255H with `OMP_NUM_THREADS=4`. The packet initialization
  uses deterministic sampling and has no random seed.
- **Remaining autonomous probe budget:** `0 / 2` (both probes exhausted;
  Probe 2 rejected on independent review — escalated to conservative
  PLIC-VOF free-surface milestone in
  [plic-vof-apic.md](../research/plic-vof-apic.md)).

| 36 s APIC reference packet | Peak speed (m/s) | Peak energy change / initial wave energy | First failure (s) | Launch rest speed (m/s) |
| --- | ---: | ---: | ---: | ---: |
| Coarse, 0.50 m / 25.0 ms | 0.435 | 7.116 | 9.90 | 6.820e-6 |
| Half-step, 0.50 m / 12.5 ms | 0.365 | 9.119 | 10.55 | 8.300e-6 |
| Fine, 0.25 m / 12.5 ms | 0.390 | 1.556 | Pass | 5.267e-6 |

`tools/coupling_survey.py --require-packet-bounds` exited 1 for the two
coarse cases. The flat-pool regression ended at 3.07e-7 m/s with maximum
absolute divergence 2.478e-5 1/s. The unequal-support regression reported
zero to Catch2's printed precision at all 40 steps. Both passed.

The CSVs, strict survey logs, and verbose rest output are under
`build/apic-free-surface/`. Each CSV was generated with
`OMP_NUM_THREADS=4 build/headless-release/flip_packet_study <level> apic reference`.
The rest command used the same thread setting and
`build/headless-release/flip_tests 'APIC keeps a hydrostatic pool at rest,APIC hydrostatic rest is independent of unequal marker support' -s`.

### Standard-method comparison for Item 1

The monolithic FLIP core deposits APIC face mass and affine momentum with
staggered trilinear weights. In the same scatter it marks occupied cells wet
and constructs a separate cell-centred sphere-union field with radius one
cell. The solver enforces the closed walls, snapshots pre-force velocities,
applies gravity to wet-adjacent interior faces, and projects with uniform
liquid density for APIC. The pressure matrix and gradient share the same
wet-to-air distance. A sign-consistent cut uses a fraction clamped to
[0.1, 1]. An inconsistent cut uses one full cell. APIC then gathers
velocity and its affine gradient before RK4 advection and box collision.
Air-only faces retain their deposited values or zero throughout the step.

[MantaFlow's APIC example](https://github.com/tum-pbs/mantaflow/blob/master/scenes/apic01_simple.py)
advects with the previous step's extended MAC field, deposits, fills faces
from weighted neighbours, marks occupied cells, applies forces and wall
conditions, projects, then extends the projected velocity into air before
APIC gather. It runs with dense sampling and skips resampling. Its
[free-surface FLIP example](https://github.com/tum-pbs/mantaflow/blob/master/scenes/flip02_surface.py)
reconstructs a particle level set for pressure and adjusts particle counts
from the level set and projected grid. Both scenes keep particles during
obstacle advection. Flowspan clamps positions and reflects normal particle
velocity on box contact. Its fixed marker count also enters the packet's
mass and energy accounting, so directly adopting count adjustment would
change the measured mass without a corresponding volume redistribution.

[Bridson's notes, §§4.5 and 6.2–6.3](https://www.cs.ubc.ca/~rbridson/fluidsimulation/fluids_notes.pdf)
use the interface crossing between cell centres for pressure and describe
extending liquid velocity into air for interpolation and transport. The
crossing assumes opposite signs at wet and dry cell centres. MantaFlow's
[pressure implementation](https://github.com/tum-pbs/mantaflow/blob/master/source/plugin/pressure.cpp)
also guards the fraction evaluation and treats very small cuts specially.
Flowspan's occupancy can label a negative sphere-union sample as air, so
its full-cell fallback can replace the ghost-fluid distance as markers
move. This is distinct from the already corrected pressure density defect.

The packet and both rest tests exercise `Simulation::step`. Split equal-step
(in-process and MPI), split multirate, and nested or rotated Chimera
(in-process and MPI) assemble separate step schedules around shared transfer
and advection. Their seam and fringe velocities have different ownership.
The probes below target the monolithic closed box and do not change those
schedules or the MPI transport.

### Probe 1: post-projection air velocity extension

A two-layer, nearest-neighbour-average MAC extension after projection,
before APIC gather and RK4, will keep stale air-side samples out of the
affine gradient and particle trajectory. Seed from pressure-valid interior
faces with a wet neighbour and hold the wall-normal faces fixed. Keep
pressure geometry, particle count, and box contact fixed.

| 36 s APIC reference packet | Peak speed (m/s) | Peak energy change / initial wave energy | First failure (s) | Launch rest speed (m/s) |
| --- | ---: | ---: | ---: | ---: |
| Coarse | 0.509 | 8.054 | 10.15 | 6.839e-6 |
| Half-step | 0.410 | 8.365 | 12.9375 | 8.357e-6 |
| Fine | 0.522 | 2.112 | Pass | 4.118e-6 |

The flat pool ended at 3.07e-7 m/s and 2.478e-5 1/s maximum absolute
divergence. The unequal-support test passed all 40 steps with speed
reported as zero to Catch2's printed precision. The strict survey failed
on both coarse energy bounds. One probe remained after this candidate
was rejected. Its patch is archived in `build/apic-free-surface/probe1.patch`.

### Probe 2: level-set pressure-cell classification

Re-run from the baseline with the existing reconstructed level set defining
both the wet-cell mask and ghost-fluid interface in monolithic APIC. This
applies the negative-inside cell classification in Bridson §6.2 and
eliminates the occupancy-versus-level-set disagreement. It keeps the
sphere radius, particle mass, transfer, projection clamp, and RK4 fixed.
The reconstructed mask can extend into cells without deposited support,
so the hydrostatic and packet bounds must be measured with the new mask.

| 36 s APIC reference packet | Peak speed (m/s) | Peak energy change / initial wave energy | First failure (s) | Launch rest speed (m/s) |
| --- | ---: | ---: | ---: | ---: |
| Coarse, 0.50 m / 25.0 ms | 0.170 | 2.510 | Pass | 7.745e-6 |
| Half-step, 0.50 m / 12.5 ms | 0.170 | 0.912 | Pass | 9.534e-6 |
| Fine, 0.25 m / 12.5 ms | 0.222 | 0.390 | Pass | 4.137e-6 |

All three 36 s packets passed `tools/coupling_survey.py --require-packet-bounds`
(exit 0), with zero `inconsistent_phi_faces` on every step after `t = 0`, and
both hydrostatic rest regressions passed. Its patch is archived in
`build/apic-free-surface/probe2.patch`.

#### Independent review & root-cause closure (Probe 2 rejected)

Independent extreme-parameter stress testing (`build/apic-free-surface/review/`)
rejected Probe 2 and reverted its solver and CI edits:

1. **Vorticity confinement blow-up:** On a zero-gravity dam break (`h = 4 m`,
   `v₀ = 8 m/s`, `vorticity_confinement = 10`), Probe 2 reached **52.4×**
   initial kinetic energy at target CFL `0.95` and **138.5×** at target CFL
   `0.225` (baseline remained `<= 1.0×` in both) because overwriting
   `grid.cell_types` fed unsupported air-layer cells into `vorticity.cpp`.
2. **Ceiling air-gap erasure & sparse drag:** A `4³` box (`h = 1 m`) with a
   `3 m` pool expanded from `48` to `64` wet cells (`phi = -0.171 m` at
   ceiling centers), silently converting an open free-surface tank into a
   sealed pure-Neumann solve. A single translating corner marker activated 8
   wet cells and slowed from `1.0` to `0.921 m/s` in one step (vs. `0.988` on
   baseline).
3. **Volume inflation & wave damping:** Probe 2 added `108 / 108 / 53.4 m³` of
   wet-cell volume on step 1 with fixed marker mass, cutting `x = 10 m`
   elevation RMS (first `8 s`) to `18% / 19% / 67%` of baseline and shifting
   fine peak negative discharge from `2.76 s` to `5.19 s`.
4. **Caller mismatch:** `WindWaterSimulation` consumes `grid.cell_types` as
   LBM obstacle geometry, while Chimera assembles APIC transfer and pressure
   directly without `Simulation::step()`.

An independent exact work-budget replay of all 7,200 baseline steps
(`build/apic-free-surface/independent/ledger.cpp`) closed the marker
mechanical-energy budget to `< 2e-10 m⁵/s²`:

- The wave packet is **not** numerically stiff (`omega * dt = 0.0397`,
  advective CFL `<= 0.022`, kinetic energy decays monotonically `0.103 → 0.006`).
- Nearly the entire upward drift is uncompensated pressure work
  `W_mismatch = sum_f (M_f - B_f) u_f^+ P_f` (`+1.692 / +2.121 / +0.475 m⁵/s²`
  vs. net mechanical change `+1.383 / +1.905 / +0.333 m⁵/s²`), driven by the
  `radius = h` sphere-union `phi` placing `phi_air = -0.171 h < 0` on all 864
  coarse surface faces and forcing the `theta = 1.0` fallback (`+0.229` already
  injected before the first occupancy change at `1.025 s`).
- Direct inspection of MantaFlow (`tum-pbs/mantaflow`: `apic01_simple.py`,
  `flip02_surface.py`, `source/plugin/flip.cpp`, `source/plugin/pressure.cpp`)
  confirmed MantaFlow does not pass `phi` in `apic01_simple.py`, uses
  `radius ≈ 0.8747 h` in `flip02_surface.py` (which still clamps `theta = 1.0`
  when `phi_fluid < phi_air < 0`), and relies on non-conservative particle
  resampling (`adjustNumber`) and PIC damping (`flipRatio = 0.97`).

Extreme-parameter regressions for the near-ceiling air gap, sparse marker
translation/free fall, and zero-gravity strong vorticity confinement were added
to `tests/flip/apic.cpp`. The planned conservative free-surface solution is
documented in [plic-vof-apic.md](../research/plic-vof-apic.md).

## Conservative PLIC-VOF + APIC resolution (Stages 2.1–2.3)

Implemented analytic 3D PLIC reconstruction (Scardovelli & Zaleski 2000),
conservative geometric VOF advection (Weymouth & Yue 2010), bounded air
velocity extrapolation, interior 2-cell vorticity confinement, and exact
plane-intersection ghost-fluid $\theta$ (`plic_theta_min = 0.2`) in
`include/flip/plic.hpp`, `src/flip/plic.cpp`, `src/flip/simulation.cpp`,
`src/flip/deposited_mass_projection.cpp`, `src/flip/vorticity.cpp`,
`src/coupling/wind_water.cpp`, and `apps/wave/packet_study.cpp`.

| 36 s APIC reference packet | Peak speed (m/s) | Peak energy change / initial wave energy | Crest at x = 10 m | Max inconsistent faces | Bounds |
| --- | ---: | ---: | --- | ---: | --- |
| Coarse, 0.50 m / 25.0 ms | 0.170 | 0.656 | 6.97 cm @ 2.75 s | 0 | Pass |
| Half-step, 0.50 m / 12.5 ms | 0.170 | 0.648 | 6.91 cm @ 2.76 s | 0 | Pass |
| Fine, 0.25 m / 12.5 ms | 0.182 | 0.076 | 7.26 cm @ 2.54 s | 0 | Pass |

All three 36 s packets pass `tools/coupling_survey.py --require-packet-bounds`
(exit 0), with maximum relative volume drift `2.02e-7`, normalized marker–VOF
L1 mismatch below `0.90%`, zero markers entering `F = 0` cells, and zero
peak-speed amplification. Against a linearized Airy reference, the fine crest
arrives `0.15 s` early and both coarse runs arrive `~0.075 s` late (the CI
acceptance gate checks speed and energy bounds, not phase convergence). All
`[plic]` and `[apic]` extreme-parameter tests (near-ceiling air gap, sparse
corner and near-wall droplet translation/free fall, dam-break volume
conservation, and zero-gravity strong vorticity confinement at CFL 0.95 and
0.225) pass.
