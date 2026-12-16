# Unsplit reference resolution and stability

The unstable reference is a FLIP energy amplification at a sparsely
sampled free-surface cell. It occurs in the unsplit solver, so the F2
interface is outside the reproduction. Changing grid spacing or particle
spacing changes whether the wave visits the unstable configuration.

## Independent resolution sweep

I ran the right-launch wave through 1.2 s with 40 and 80 steps per
1/120 s output interval. The crest height stayed at 1/32 m and the seed
shape, wall model, probe locations, and 32³ surface measurement bins
stayed fixed. Each particle set discretizes the same initial shape.
Changing particle spacing changes the finite sampling of that shape,
including the height of its top marker layer. Each run used a nominal
FLIP retention of 0.95 per 1/240 s.

| Sweep | Grid | Seed spacing | Markers | Peak 40-to-80 probe difference | Peak marker speed at 80 |
| --- | --- | --- | ---: | ---: | ---: |
| Grid only | 24³ | 1/64 m | 66,560 | 1.140 mm | 0.266 m/s |
| Both baselines | 32³ | 1/64 m | 66,560 | 101.652 mm | 20.128 m/s |
| Grid only | 48³ | 1/64 m | 66,560 | 1.791 mm | 0.261 m/s |
| Particles only | 32³ | 1/48 m | 28,032 | 1.084 mm | 0.148 m/s |
| Particles only | 32³ | 1/80 m | 129,760 | 0.583 mm | 0.262 m/s |

The grid-only runs used identical initial markers in the same order.
The non-failing entries show sensitivity over this pair of timesteps.
They cannot establish a converged numerical reference from two time
levels. The 32³ and 1/64 m probe trace reproduced the earlier 80-step
control at every sample.

## Isolating the growth

Between 0.650 and 0.6583 s, marker kinetic energy per unit mass increased
from approximately 0.00007385 to 0.02372 J/kg. Mean particle height rose
slightly, and sampled post-projection divergence stayed below 1e-4 s⁻¹
at both times. The growth preceded the large probe excursion and occurred
at a Courant number far below one.

I saved the particle configuration at 0.650 s, then repeated particle-to-grid
transfer, projection and grid-to-particle transfer with positions fixed and
gravity disabled. Sampled energy already grew with the normal extrapolation.
Removing extrapolation from both grid passes also reproduced the growth.
A snapshot at 0.600 s did not amplify energy in the same frozen test. This
localizes the failure to the later particle configuration and the transfer
and projection loop.

At 0.650 s the growing mode concentrates along the thin wet row at
approximately x = 0.720 m and y = 0.250 m. On a representative cell in the row,
the vertical face deposition weights immediately below and above it are
3.617 and 0.01039. They differ by a factor of about 348. The marker-count
wet mask includes the cell as soon as a marker enters it. Its upper face
can therefore carry very little deposited mass while participating in the
same grid projection as the lower face.

The transfer averages face momentum using these deposited weights. The
current pressure solve uses the uniform MAC face metric. Decreasing
unweighted grid velocity energy can therefore increase energy in the
deposited-mass metric that connects the projection to the particles.

| Frozen projection, with extrapolation disabled | Specific marker kinetic energy after 100 cycles | Unweighted grid energy change on cycle 100 | Mass-weighted grid energy change on cycle 100 |
| --- | ---: | ---: | ---: |
| Production SOR | 0.679068 J/kg | −2.08% | +19.76% |
| Double-precision CG with the same uniform coefficients | 0.679062 J/kg | −2.08% | +19.76% |
| Same CG with inverse deposited-face mass in the projection | 0.00007087 J/kg | −5.88% | −0.003% |

All three runs started at 0.00007385 J/kg. The last experiment replaces
the uniform projection with one that minimizes the kinetic correction in
the deposited-mass metric. It uses the reciprocal of each positive face
weight as the pressure coefficient and unit weight on an empty face.
Changing the linear solver and precision had no material effect with the
uniform coefficients. Changing the metric suppressed the growing mode
in this controlled fixture.

## Reproduction and scope

The experiment used the working tree based on
`1e75faf2e759f54341a744434fca824f8fcacb5c`, GCC 15.2.0,
`-std=c++23 -O3 -DNDEBUG -fopenmp`, and one OpenMP thread. The study
bundle contains the diagnostic sources, source hashes, CSVs, and
`reproduce.sh`. Extract it under `build/reference-resolution/`
and run:

```sh
bash build/reference-resolution/reproduce.sh
```

The script changes the grid constant in a build-local header and compiles
only the unsplit core for each grid. It leaves the project's default grid
and production projection intact. In the freeze experiment, `80 78`
means 80 steps per output sample and a snapshot after 78 samples.

The weighted solve is a diagnostic. Production adoption would require
testing the resulting pressure and wave dynamics, including the treatment
of nearly empty faces and the transfer of velocity into air. F2 remains
open until a stable unsplit reference gives controlled error estimates.

## Reference projection fix

The independent wave reference now uses the deposited face masses in
both the pressure equation and its face corrections. It skips velocity
extrapolation during transfer to preserve the mass metric. The F1
comparison still uses the uniform metric in both solvers so they solve
the same discrete equations. The
[method notes](../methods/flip.md#deposited-mass-projection)
describe the reference projection.

The frozen 0.650 s snapshot used in the diagnosis was replayed with the
implemented projection. After 120 force-free cycles, specific marker
kinetic energy was 0.00007040 J/kg, down from 0.00007385 J/kg. A four-marker
regression also exercises the transfer and projection cycle directly.
For its uneven face weights, the legacy projection increases particle
energy by 2.2% and the deposited-mass projection reduces it.

I ran both 66,560-marker launches on the 32³ grid through 1.2 s, sampling
at 120 Hz with one OpenMP thread. At 160 steps per sample the maximum
marker speed was below 0.269 m/s in both directions. Across all eight
runs, the maximum divergence at the sampled times was below 2.6e-5 s⁻¹.
The comparable uniform-metric 80-step right launch reached 20.13 m/s.

| Steps per sample | Left RMS probe difference vs 160 | Right RMS probe difference vs 160 |
| ---: | ---: | ---: |
| 20 | 0.306 mm | 0.304 mm |
| 40 | 0.230 mm | 0.228 mm |
| 80 | 0.162 mm | 0.163 mm |

The RMS comparison improves with refinement against the same 160-step
control. Pointwise maxima are sensitive to the sampled surface. The
80-to-160 peak differences are 1.55 mm and 1.72 mm, compared with
40-to-80 peak differences of 0.72 mm and 1.17 mm. The probe uses the
highest marker in each column. A marker moving between columns can
change that maximum abruptly. The finite-resolution reference is stable
in this sweep, with remaining uncertainty in pointwise surface maxima.

The 32³ runs used GCC 15.2.0, portable headless Release at
`-O3 -DNDEBUG`, and the working tree based on the revision recorded
above, including the deposited-mass projection. Reproduce from the
project root:

```sh
cmake --build --preset headless-release --target flip_multirate_wave
mkdir -p build/reference-weighted/final
for side in left right; do
  for steps in 20 40 80 160; do
    OMP_NUM_THREADS=1 ./build/headless-release/flip_multirate_wave --reference "$side" "$steps" 144 \
      > "build/reference-weighted/final/$side-$steps.csv"
  done
done
```

The F1 wave CSV still matches the baseline byte for byte. F2 now calls
the same deposited-mass operator as the independent reference. See
the [matched-projection wave study](multirate-wave.md#matched-projection-refinement)
for the interface accuracy comparison.

For the right launch I also measured an independent marker-volume height
at the same two probe locations. It sums marker volumes over the tank
width with a normalized triangular footprint in x of half-width 2h.
Unlike a column maximum, its value changes continuously as a marker
crosses the footprint. The RMS differences between successive time
levels were 0.0481, 0.0361, and 0.0238 mm. The corresponding maxima were
0.1173, 0.0955, and 0.0667 mm. This supports temporal refinement of the
bulk wave even though the maximum-height probes still have local jumps.
