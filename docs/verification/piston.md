# Earlier FLIP–piston verification

Milestone numbers below refer to the original piston plan. See the [active fluid milestones](../research/coupling-roadmap.md) for current work.

## Standalone FLIP baseline

The baseline used the working tree before the milestone edits, over Git HEAD
`3622aa2d490b16dbf71c0c9e2d16de247e4b24fc`. It includes the existing local
solver refactor. The Release suite passed all 21 tests, including exact equality
between one and four OpenMP threads over five steps, zero normal wall velocity
in the two-cell projection fixture, and post-projection divergence within
`1e-3` in the projection and converging-particle fixtures.

The standalone headless workload used the default deterministic block
(32,768 particles, no RNG), a 32³ MAC grid in the unit cube, FLIP ratio 0.95 and
240 steps at `1.0f / 120.0f` seconds. Builds used the portable
`headless-release` preset with GCC 15.2.0 and OpenMP on an Intel Core Ultra 7
255H.

| OpenMP threads | Baseline median (range), ms/step | Milestones 1–2 median (range), ms/step |
| --- | --- | --- |
| 1 | 1.663 (1.643–1.723) | 1.595 (1.587–1.619) |
| 4 | 0.718 (0.710–0.724) | 0.701 (0.679–0.703) |

These are three alternating runs per binary and thread count on the same
machine. The executables had identical SHA-256 hashes, so the timing
differences reflect run-to-run variation. These runs measure the standalone
timestep. The coupling driver copies the full state once per attempted window.

A diagnostic probe reported final maximum particle speed **1.560156584**,
final maximum absolute divergence **3.242492676e-05**, and peak maximum
absolute divergence over 240 steps **0.001338720322**, identical at the
reported precision before and after the changes and at one and four threads.

## Piston and rejected windows

The independent piston test applies 3.75 N to a 2.5 kg piston for 100 steps
of 0.013 s. The reference uses the closed-form position and velocity from
the initial state at every sample. Maximum errors were approximately
**4.44e-16 m** and **1.0e-15 m/s**, with absolute tolerances of **1e-12 m**
and **1e-12 m/s**.

The replay test warms up the real FLIP solver and piston to an accepted
boundary. Each 1/32 s window takes four FLIP steps and two piston steps. A
trial exchange changes the FLIP blend setting and appends a history entry.
After both participants advance, the test forces rejection and separately
forces an exception. In both cases the accepted clock, history, settings,
piston, FLIP fields, stage timings, and previously published frames agree
exactly with the saved boundary. Neither attempt publishes a frame. The
retry and the next accepted window agree exactly with the clean trajectory
on the particle arrays, all exposed grid fields, settings, piston state,
clock, history, and published frame samples. Runtime stage timings are
checked for preservation on rollback. The replay test runs at one and four
OpenMP threads.

All 23 tests passed under `headless-debug`, `headless-release`, and
`sanitizers` (ASan and UBSan). The transaction uses one owned snapshot per
attempt, including solver caches and the immutable grid geometry values.
The existing lightweight coupling helper is still available to value-state
callers.

## Reproduction

Build and test the baseline before editing and save its executable with
`cp build/headless-release/flip_headless build/headless-release/flip_headless-baseline`.
Then run the same verification on the updated tree.

```sh
for preset in headless-debug headless-release sanitizers; do
  cmake --preset "$preset" &&
    cmake --build --preset "$preset" -j 4 &&
    ctest --preset "$preset" || exit 1
done
OMP_NUM_THREADS=4 build/headless-release/flip_tests '[piston]' -s
for threads in 1 4; do
  for run in 1 2 3; do
    OMP_NUM_THREADS=$threads build/headless-release/flip_headless-baseline
    OMP_NUM_THREADS=$threads build/headless-release/flip_headless
  done
done
```

For the numerical baseline, save this probe as `/tmp/flip-coupling-probe.cpp`
and run it against the Release library from each tree.

```cpp
#include "flip/simulation.hpp"
#include <algorithm>
#include <iomanip>
#include <iostream>

int main() {
    flip::Simulation fluid;
    float peak = 0;
    for (int i = 0; i < 240; ++i) {
        fluid.step(1.f / 120);
        peak = std::max(peak, fluid.diagnostics().max_abs_divergence);
    }
    const auto d = fluid.diagnostics();
    std::cout << std::setprecision(10) << d.max_speed << ' '
              << d.max_abs_divergence << ' ' << peak << '\n';
}
```

```sh
c++ -O3 -std=c++23 -fopenmp -Iinclude /tmp/flip-coupling-probe.cpp \
  build/headless-release/libflip_core.a -o /tmp/flip-coupling-probe
OMP_NUM_THREADS=1 /tmp/flip-coupling-probe
OMP_NUM_THREADS=4 /tmp/flip-coupling-probe
```

## Milestone 3 — prescribed piston motion

The chamber pressure projection uses a boundary-fitted MAC grid whose x
extent is the instantaneous interval from piston to outlet. The piston face
receives the prescribed world-frame velocity. The four side walls are
impermeable slip walls. The outlet pressure is applied at the face, half a
cell from the last center. The pressure solve uses a relative residual
tolerance of 1e-10 in double precision and stores the corrected MAC fields in
single precision. The reported axial force is the signed left-wall pressure
traction integrated over the face area using adjacent cell pressures.

The benchmark follows [Banks et al., Part II, §8.1](https://www.overtureframework.org/publications/AStablePartitionedFSIAlgorithmForRigidBodiesAndIncompressibleFlowPartII_BanksHenshawSchwendemanTang.pdf#page=15).
The two-dimensional solution is extruded over a unit span. The chamber has
unit cross-sectional area, unit fluid density, outlet at x = 1.5 m, and
interface position xI(t) = 0.5 + 0.25 sin(2πt) m. With unit body mass, the
prescribed outlet pressure is pL = −[1 + (L − xI)] xI″. The reference is
u = xI′, p(x) = pL + (L − x) xI″, and force F = −p(xI) times the piston
area. The test starts from the analytical velocity, carries the projected
grid velocity forward for one full cycle, and evaluates errors at every
step. It exercises the chamber projection with a prescribed piston.

### Spatial refinement

The step size is 1/80 s. The reference substitutes the step-average
acceleration [xI′(t) − xI′(t − dt)]/dt for xI″ to isolate spatial errors.
Reconstructed pressure uses the piecewise-constant cell value and measures
its maximum error through each cell, including the two one-sided endpoints.

| MAC cells (x × y × z) | Center pressure error (Pa) | Reconstructed pressure error (Pa) | Piston force error (N) |
| --- | ---: | ---: | ---: |
| 10 × 2 × 2 | 6.45e-6 | 0.616217 | 0.616216 |
| 20 × 4 × 4 | 6.63e-6 | 0.308109 | 0.308108 |
| 40 × 8 × 8 | 6.84e-6 | 0.154055 | 0.154054 |

The linear pressure profile is represented to within the 2e-5 Pa tolerance
at cell centers. The piecewise-constant pressure reconstruction and
wall traction both converge at first order. The test requires error ratios
within 0.1% of two and fine-grid force error below 0.16 N.

### Temporal and joint refinement

These sweeps use the continuous analytical acceleration. Center-pressure
time refinement holds the grid at 20 × 4 × 4. The force sweep doubles the
grid resolution in all directions while halving the timestep.

| Step size (s) | Center pressure error (Pa), fixed grid | Piston force error (N), refined grid |
| --- | ---: | ---: |
| 1/40 | 0.785883 | 1.054176 |
| 1/80 | 0.391143 | 0.527831 |
| 1/160 | 0.195042 | 0.264302 |

The measured error ratios were 2.009 and 2.005 for pressure and 1.997 and
1.997 for force. The regression requires ratios above 1.9 and finest errors
below 0.21 Pa and 0.28 N, respectively.

Across the spatial sweep, the peak piston-relative normal speed was
5.27e-8 m/s, the peak absolute relative volume flux was 5.27e-8 m³/s, and
the peak post-projection absolute divergence was 1.01e-13 s⁻¹. The flux and
normal-speed tolerances are 1e-7 in their respective units. The divergence
tolerance is 1e-6 s⁻¹. An independent 3D manufactured-gradient test checks
the transverse corrections and signed traction. A constant-pressure test
checks the pressure offset and nonzero wall load at zero divergence.

The chamber solve is serial. The benchmark passed with OpenMP configured for
one and four threads. All 26 tests passed with the Debug, Release, and
ASan/UBSan presets listed above. The standalone closed-box headless
executable has the same SHA-256 as the captured pre-milestone baseline.

```sh
for threads in 1 4; do
  OMP_NUM_THREADS=$threads build/headless-release/flip_tests '[piston][projection]' -s
done
```
