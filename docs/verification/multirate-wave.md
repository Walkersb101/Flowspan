# Multirate wave verification

The fixed-relaxation 2:3 wave stalled near 0.208 s. At its largest
residual, the pressure trace was wet on one side and dry on the other.
The residual decreased by only about 2.6% per correction and shorter
windows still exhausted the budget. Bounded vector Aitken relaxation
passed the same section of the wave with the original interface tolerance.

The following Release runs used one OpenMP thread and the split-tank
wave scenarios. Each reference used twice as many local steps as the
finer domain over each accepted window.

| Launch | Local step counts | Nominal window | Accepted simulated time | Peak absolute probe error | Peak divergence | Crossings | Max iterations per accepted window |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Left | 2 and 3 | 1/120 s | 1.200 s | 0.003058 m | 2.505e-5 s⁻¹ | 2,112 | 10 |
| Left | 2 and 3 | 1/240 s | 1.200 s | 0.004155 m | 2.515e-5 s⁻¹ | 1,631 | 15 |
| Right | 5 and 3 | 1/120 s | 1.196 s | 0.001933 m | 2.503e-5 s⁻¹ | 1,657 | 44 |

Maximum volume-transfer mismatch between the prescribed local traces was
3.66e-19 m³ across these runs. This measures the agreement of the grid
fluxes. Marker crossings are a separate accounting system. On the 144
shared sample times, using the finer unsplit run as a common reference,
the peak probe error was 0.003010 m for the coarse run and 0.004155 m for
the fine run. RMS error across both probes was 0.000839 m and 0.001698 m,
respectively. These runs establish iteration convergence and crossing
through the seam. They do not establish convergence under window refinement.

```sh
OMP_NUM_THREADS=1 ./build/headless-release/flip_multirate_wave left 2 3 144 1 > build/f2-aitken-left.csv
OMP_NUM_THREADS=1 ./build/headless-release/flip_multirate_wave left 2 3 288 2 > build/f2-aitken-left-fine.csv
OMP_NUM_THREADS=1 ./build/headless-release/flip_multirate_wave right 5 3 144 1 > build/f2-aitken-right.csv
```

## Timestep refinement with a fixed damping rate

The results above used a fixed PIC blend per local step. Halving the
window doubled the number of applications of that blend per simulated
second. The same problem affected the unsplit control. F2 and its control
now use a retention factor of $0.95^{\Delta t/(1/240\,\mathrm{s})}$.
The ordinary F1 solver retains its original timestep and blend.
Tightening the interface tolerance in proportion to window length was
tested separately. It did not resolve the increase in probe error and
was left out of the final change.

For the left launch with 2 and 3 local steps, both runs reached 1.2 s.
The errors below use the finer unsplit run as the same reference at
the 144 coarse output times.

| Window | Peak absolute probe error | RMS error across both probes |
| --- | --- | --- |
| 1/120 s | 3.389 mm | 1.184 mm |
| 1/240 s | 2.199 mm | 0.631 mm |

These are two refinement levels for one wave case. They measure the
effect of the damping correction without assigning a convergence order.
The left-launch commands above reproduce the two settings with the
current solver.

The right launch with 5 and 3 local steps also completed both runs, with
one shortened window in the fine run. At 143 common sample times through
1.192 s, interpolating the fine trace and using its unsplit control as a
common reference, peak error fell from 3.374 mm to 3.167 mm. RMS error rose
from 0.986 mm to 1.062 mm. Time-scaled damping removes one source of
timestep dependence. These results still do not establish uniform
temporal convergence across directions and metrics.

### Independent reference sensitivity

The coupled runs were held fixed while refining the unsplit control.
All controls used the same 32³ grid, initial markers, and time-scaled PIC
blend. They sampled both probes at 120 Hz through 1.2 s. Compare the
coupled and control traces at the common 143 times through 1.192 s, using
linear interpolation where a retry shifted a coupled output time.

| Unsplit steps per sample | Right-launch coarse RMS | Right-launch fine RMS |
| --- | --- | --- |
| 20 | 1.027 mm | 1.118 mm |
| 40 | 1.051 mm | 0.780 mm |
| 80 | 24.655 mm | 25.064 mm |

The change from 20 to 40 steps shifts the right-launch control by as
much as 3.35 mm across the two probes. The change from 40 to 80 shifts
it by as much as 101.65 mm. The left-launch control also departs when
going from 40 to 80, by up to 54.99 mm. In a diagnostic right-launch
build, scaling the unsplit absolute divergence tolerance by
`dt / (1/240 s)` still left a 96.02 mm difference between the 40- and
80-step controls. That experiment does not support attributing the
departure to the absolute stopping criterion alone.

The right-launch refinement trend depends on the control. Keep F2's
temporal acceptance open until the unsplit reference is controlled,
including checks with particle and grid resolution varied separately.
A convergence study needs a reference whose uncertainty is smaller
than the change being judged.

```sh
OMP_NUM_THREADS=1 ./build/headless-release/flip_multirate_wave --reference right 20 144 > build/f2-reference-right-20.csv
OMP_NUM_THREADS=1 ./build/headless-release/flip_multirate_wave --reference right 40 144 > build/f2-reference-right-40.csv
OMP_NUM_THREADS=1 ./build/headless-release/flip_multirate_wave --reference right 80 144 > build/f2-reference-right-80.csv
```

The subsequent [reference resolution study](reference-resolution.md)
varied grid and marker spacing separately and isolated the growth to
the transfer and pressure projection on the unstable particle configuration.

## Matched-projection refinement

This sweep uses the same deposited-mass pressure operator in both F2
participants and the independent unsplit control. The tests recover
the unsplit projection with prescribed seam velocity and uneven face
masses, including a face between liquid and air. The pressure tolerance
applies to the **window average**. Keeping the former fixed integral
tolerance let the allowable average jump grow as the window shrank.
With that earlier test, the left-launch column probe RMS error grew
from 0.809 mm to 3.453 mm over the same three window sizes.

The runs used 66,560 markers, the 32³ MAC grid, one OpenMP thread,
GCC 15.2.0, and the portable headless Release build at
`-O3 -DNDEBUG` on the working tree based on
`1e75faf2e759f54341a744434fca824f8fcacb5c`.
All six runs reached 1.2 s on the requested schedules. Errors use the
same independent 160-step control and all 144 common sample times. The
two columns report RMS differences across both probes in millimetres.

| Launch | Counts | Exchange window | Column maximum | Marker-volume height |
| --- | --- | --- | ---: | ---: |
| Left | 2 and 3 | 1/120 s | 0.495 | 0.275 |
| Left | 2 and 3 | 1/240 s | 0.436 | 0.188 |
| Left | 2 and 3 | 1/480 s | 0.384 | 0.140 |
| Right | 5 and 3 | 1/120 s | 0.446 | 0.224 |
| Right | 5 and 3 | 1/240 s | 0.395 | 0.160 |
| Right | 5 and 3 | 1/480 s | 0.374 | 0.129 |

Maximum projected divergence was 2.54e-5 s⁻¹, and the two prescribed
volume ledgers agreed within 3.12e-19 m³ per window. Each run recorded
1,984 marker crossings. A separate 1:1 comparison at the same 1/120 s
timestep on both sides and in the unsplit control gave 0.145 mm RMS
marker-volume height difference for either launch. This separates the
effect of the partition and its finite pressure tolerance from the
effect of subcycling.

RMS improved at each refinement for both launches. The right-launch
maximum of the column-height error rose slightly from 1.739 to 1.782 mm
in the last refinement. The coupled study compares against a common,
finer control, so its errors still include the time-integration
difference. A separate right-launch run with a fourfold tighter pressure tolerance
(0.0015 m²/s²) also completed all three levels. Bulk RMS errors were
0.279, 0.193, and 0.131 mm. Column RMS errors were 0.417, 0.379, and
0.344 mm. The decreasing RMS trend survives tightening. Its absolute
values still depend on the tolerance. The column-height peaks in that
check increased from 1.442 to 1.533 mm. The results support the seam discretization on these cases. The subsequent
investigations resolved the peak-error increase and sealed-domain pressure
matching below; multirate MPI remains open.

## Peak error and stopping-tolerance diagnosis

Inspection of the individual markers in the right-launch probe columns
(`ix=19: [0.59375, 0.625)` and `ix=20: [0.625, 0.65625)`) showed that the
small column-maximum peak increases (`1.739 → 1.782 mm` at default tolerance
and `1.442 → 1.479 → 1.533 mm` at 0.0015 m²/s²) are a hard bin-boundary
artifact of the column-maximum observable:

- Because the wave is uniform in `z` (`z`-spread ≤ 0.001 mm), an entire
  32-marker top row crosses a column boundary simultaneously, shifting one
  column by ~3.5 mm (~1.75 mm in the two-column probe average).
- The unsplit reference exhibits the same rising column-maximum peak against
  the 160-step control at `t = 0.9417–0.9667 s`: 1.499 mm (`20`), 1.622 mm
  (`40`), and 1.719 mm (`80`), driven by a 0.38 mm horizontal shift of top
  row `id=22465` across `x = 0.65625`. The reference's own column-maximum
  uncertainty (1.719 mm) already matches the F2 peak.
- In the F2 right launch at `t = 0.9500–0.9583 s`, top row `id=24512` is
  still inside `ix=19` in `ref160` (`x = 0.62381` / `0.62429`) while both
  `div=2` and `div=4` sit just across `x = 0.62500` in `ix=20` (`div=4` is
  closer in both `x` and `y`). Simultaneously, `ix=19` (`id=25536`) converges
  toward `ref160` (under tight tolerance its `ix=19` error drops 13× from
  −0.263 mm to +0.020 mm), removing a sign cancellation against the +3.05 mm
  bin-crossing jump in `ix=20`.

Every continuous and per-marker error measure decreases monotonically under
refinement against `ref160` (right launch, `5:3`):

| Window | Tolerance (m²/s²) | Marker-volume peak (mm) | Per-marker RMS at `t=0.95 s` (mm) | Per-marker max at `t=0.95 s` (mm) |
| --- | ---: | ---: | ---: | ---: |
| 1/120 s | 0.006 | 0.534 | 1.248 | 8.718 |
| 1/240 s | 0.006 | 0.342 | 0.956 | 7.382 |
| 1/480 s | 0.006 | 0.331 | 0.719 | 5.683 |
| 1/240 s | 0.0015 | 0.483 | 0.894 | 7.284 |
| 1/480 s | 0.0015 | 0.361 | 0.639 | 5.590 |

A `1:1` equal-step tolerance sweep (`dt = 1/120 s`, 144 steps, right launch vs
unsplit at the same timestep) confirmed clean convergence to the unsplit
solver as the stopping tolerance tightens:

| Pressure tolerance (m²/s²) | Column RMS / Peak (mm) | Volume RMS / Peak (mm) | Final marker RMS / Max (mm) | Avg / Max iterations |
| ---: | ---: | ---: | ---: | ---: |
| 6.0e-3 | 0.211 / 1.526 | 0.145 / 0.415 | 0.540 / 3.261 | 5.8 / 11 |
| 1.5e-3 | 0.037 / 0.303 | 0.037 / 0.102 | 0.180 / 1.629 | 12.4 / 23 |
| 3.0e-4 | 0.0072 / 0.020 | 0.0076 / 0.023 | 0.039 / 0.422 | 27.7 / 50 |

Holding the stopping tolerance fixed at 0.006 m²/s² while refining only the
window leaves a ~0.33 mm opposite-side volume-height plateau at `t = 1.2 s`
(+0.312, +0.340, +0.331 mm on the right launch; +0.316, +0.345, +0.348 mm on
the left launch), which drops to ~0.10 mm (+0.078, +0.103, +0.104 mm) at
0.0015 m²/s².

## Fully wet and half-sealed coupled verification

Prior to adding common-gauge and zero-flux seam handling, every nontrivial
fully wet or half-sealed configuration rejected on iteration 2 because
independent local zero-mean pressure gauges turned mean-pressure differences
into incompatible net seam flux. With zero-sum seam velocity enforcement and
mean-jump gauge elimination:

- On a `48³` (110,592-marker) fully wet asymmetric vortex over 0.1 s (3,360
  seam crossings), `1:1` F2 at 1e-4 m²/s² matched the equal-step unsplit
  reference to 0.000147 mm RMS / 0.00149 mm max marker position error and
  2.19e-6 m/s RMS velocity error (`|volume| ≤ 9.0e-20 m³`, `div ≤ 2.39e-5 s⁻¹`).
- Refining `2:3` multirate on the same fully wet vortex against a 480-step
  unsplit control (`div = 1, 2, 4` at `tol = 0.0015`) reduced marker position
  RMS from 0.0817 → 0.0492 → 0.0375 mm and velocity RMS from
  1.77e-3 → 9.43e-4 → 5.32e-4 m/s (`|volume| ≤ 6.6e-20 m³`).
- Unit tests cover fully wet symmetric and asymmetric multirate flows,
  half-sealed coupling (left or right sealed against a free-surface peer,
  recovering the air-anchored pressure gauge), and mid-window sealing.

## Runtime optimization benchmark

Four optimizations were benchmarked like-for-like (portable headless Release,
`-O3 -DNDEBUG`, GCC 15.2.0, `OMP_NUM_THREADS=1`, 144 windows = 1.2 s, 3 runs
each): hoisting window-start deposition and reusing trial storage across
iterations, fast-pathing zero-crossing advection intervals, branchless
sentinel SpMV with fused CG passes and precomputed inverse diagonal, and
intra-window per-substep CG warm-starting.

| Case (144 windows) | Baseline median (spread), wall s/sim s | Optimized median (spread), wall s/sim s | Speedup | Max marker-volume diff vs baseline | Max divergence |
| --- | ---: | ---: | ---: | ---: | ---: |
| Right `5:3` | 16.21 (15.79–16.23) | 10.26 (10.08–10.34) | 1.58× | 0.0144 mm | 2.50e-5 s⁻¹ |
| Left `2:3` | 9.17 (9.01–9.43) | 6.37 (6.27–6.41) | 1.44× | 0.0041 mm | 2.51e-5 s⁻¹ |

```sh
cmake --build --preset headless-release --target flip_multirate_wave
mkdir -p build/f2-mass/pressure
app=./build/headless-release/flip_multirate_wave
for side in left right; do
    OMP_NUM_THREADS=1 "$app" --reference "$side" 160 144 > "build/f2-mass/pressure/$side-reference.csv"
    OMP_NUM_THREADS=1 "$app" --reference "$side" 1 144 > "build/f2-mass/pressure/$side-reference-equal.csv"
    OMP_NUM_THREADS=1 "$app" "$side" 1 1 144 1 > "build/f2-mass/pressure/$side-equal.csv"
    for divisor in 1 2 4; do
        if [ "$side" = left ]; then left_steps=2; else left_steps=5; fi
        OMP_NUM_THREADS=1 "$app" "$side" "$left_steps" 3 "$((144 * divisor))" "$divisor" \
            > "build/f2-mass/pressure/$side-$divisor.csv"
    done
done
```
