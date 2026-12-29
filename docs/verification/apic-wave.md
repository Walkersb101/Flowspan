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

- **Baseline on `main` (`7c87679`, standard trilinear MAC APIC):**
  `0.50 m / 25.0 ms` fails at `9.90 s` (`7.116×`), `0.50 m / 12.5 ms` fails at
  `10.55 s` (`9.119×`), `0.25 m / 12.5 ms` passes (`1.556×`).
- **Remaining autonomous probe budget:** `2 / 2` (standard published methods
  only; no custom half-edge vectors or unpublished persistent marker state).
- **Probes recorded:** none yet on `main` since Step 0 close-out.
