# Solver consolidation plan

Flowspan will compose five solver contracts. Each solver owns its equations,
state, and numerical stages. Applications choose initial and boundary data.
Coupling transfers quantities between solvers, and time and transport drivers
schedule the shared stages.

| Solver | Responsibility |
| --- | --- |
| LBM | Air populations, collision, streaming, and boundary fluxes across local, nested, and distributed grids |
| FLIP | Incompressible particle–grid liquid, including FLIP and APIC transfer, pressure, and marker trajectories |
| Spray | Droplet and tracer motion, deposition, and removal |
| SPH | Interacting liquid particles and their forces |
| Ocean | Exterior wave fields and shelf evolution behind one public interface |

## Implementation sequence

1. **Remove the closed-column APIC fork.** Preserve the prototype, results,
   and reproduction instructions. Remove the public overload and
   experiment-only packet switch. Keep the uniform-density hydrostatic fix,
   the unequal-support and subcell-pressure regressions, and the ordinary
   packet study. Verify the standard benchmark still runs the failing path.
2. **Consolidate the shared FLIP stages.** Use one pre-force velocity snapshot
   and one pressure-density decision where the same equations apply.
   Preserve exchange order, the multirate donor increment, Chimera's fringe
   overrides and rotated gravity, and rejection and replay. Keep differences
   in force support and seam pressure explicit until matched tests justify a
   common numerical rule. Use the existing scatter, gather, and advection.
3. **Fix the shared APIC free-surface defect.** Measure where occupancy and
   signed distance disagree, and relate pressure and marker potential-energy
   changes to the first wet-cell transitions. Test the shared reconstruction
   and trajectory changes against a manufactured surface and then the
   original three 36-second packets. Keep the limits of 0.6 m/s peak speed
   and four times the initial wave-energy scale. Verify production inlet,
   voxel walls, and Chimera callers. Measure phase and amplitude separately.
4. **Consolidate LBM.** Audit which local and MPI collision, forcing,
   streaming, and wall updates already share code. Share the compatible
   numerical stages and leave halo exchange with the drivers. Test local,
   nested, and distributed parity, walls, and refinement.
5. **Consolidate Spray and SPH.** Inventory the transport, promotion, and
   reentry rules in the waterfall and ocean callers. Give each physical
   operation one owner. Preserve marker mass and momentum at ownership
   changes, and distinguish visual tracers from liquid mass in budgets.
6. **Consolidate Ocean and the coupling.** Give the exterior and shelf one
   ocean entry point. Make exchange data and its signs, units, and ownership
   explicit. Reuse the production air, liquid, and spray solvers across
   scene drivers. Check resting coupled cases, reciprocal transfer and
   pressure work, and wave returns before claiming ocean acceptance.
7. **Verify and enforce.** Run the focused and complete suites through the
   public callers, including MPI and the viewer where applicable. Check for
   new or obsolete solver targets and public entry points in review.
   Document the final contracts and keep unresolved numerical gaps visible.

## Progress

- **Baseline recorded.** The ordinary APIC case at 0.5 m / 12.5 ms first
  exceeds the energy limit at 19.65 s and reaches 5.703 times the initial
  wave energy. Results are in `build/solver-consolidation/baseline-half-step.csv`.
  The closed-column experiment changed both the pressure interface and
  advection. Its source snapshot is in
  `build/solver-consolidation/column-experiment.tar`, and its measurements
  are in the [APIC verification record](../verification/apic-wave.md).
- **Review recorded.** Astra identified two immediately shareable stages
  and a separate predicted wet–air seam pressure inconsistency. Establish
  the seam result with a manufactured test before changing its equations.

- **Closed-column fork retired.** Removed its core source, public stepping
  overload, packet option, and experiment-only tests. Kept the subcell
  atmospheric pressure, unequal-support hydrostatic rest, and RT0 advection
  regressions. The ordinary APIC timestep remains the packet study's liquid
  entry point.
- **FLIP stages shared.** Monolithic, equal-step, multirate, and Chimera use
  the same pre-force face snapshot at their existing stage boundaries.
  Monolithic and Chimera use the same transfer-to-pressure-density decision.
  Boundary exchanges, force support, halo scheduling, and warm starts retain
  their existing semantics. The initial headless consolidation passed 287
  tests.
- **Wet–air seam resistance corrected.** The manufactured comparison used
  the unsplit seam velocity with a wet–air distance of 0.4 cell. Both wet-side
  orientations exposed a pressure-trace mismatch of 0.0132353 m²/s². The
  multirate trace now divides the same atmospheric face resistance used by
  the unsplit stencil. The two checks pass within 0.00001 m²/s². This change
  concerns the split seam. The monolithic APIC packet remains an independent
  acceptance case.
- **LBM wall equation shared.** Local and distributed LBM now call the same
  moving-wall population reflection. Collision already shares its numerical
  kernel. Nested LBM continues to advance the local solver at each level.
  Local and MPI streaming layouts remain separate drivers.
- **Spray ownership made explicit.** Droplets, mist and foam use the shared
  Spray headers and build target from both waterfall and coastal coupling.
  Their equations are unchanged. SPH still has one solver and retains
  interacting liquid fragments until transfer back to FLIP. The fragment
  fallback and coupling budgets still need separate acceptance.
- **Ocean ownership consolidated.** Spectral evaluation and shelf evolution
  build under Ocean. Viewer and headless Ocean callers use the same runtime
  entry point. The existing shelf and spectral numerical tests are retained.
  All 288 headless Release tests passed after these changes. MPI/viewer,
  sanitizer checks, and standard APIC packet reruns are in progress.
- **Production verification.** The Release suite with MPI and the viewer
  passed 317 tests, including distributed LBM, split replay, rotated Chimera,
  and the coupled Ocean runtime. The 24-frame lighthouse smoke completed
  with live spray, foam, and air. A longer run is checking SPH promotion in
  the same coupled scene.
- **APIC geometry measured through the standard step.** The packet CSV
  records wet–air face counts, inconsistent signed-distance samples, wet
  mask transitions, and the marker potential-energy component. In the
  coarse 12.5 ms case, all 864 wet–air faces disagreed with the signed
  distance at launch. The first occupancy change at 1.05 s added two wet
  cells. Marker potential rose from 2.141 to 3.429 m⁵/s² over 36 s.
  The original energy failure reproduces at 19.65 s with the shared
  implementation. This confirms the geometry inconsistency is present
  before the first transition and leaves open how much of the energy drift
  comes from transport. Step 3 remains open.
- **Five-solver integration exercised.** A 72-frame run of the lighthouse
  shelf scene used the original simulation settings and a reduced output
  surface grid. The cache recorded up to 2,194 spray particles and 10 active
  SPH fragments. Peak air Mach was 0.0594 and peak water speed was 3.59 m/s.
  This is an integration run, with no inference about storm prediction or
  reciprocal ocean-boundary accuracy. Scene and results are under
  `build/solver-consolidation/lighthouse-five-solvers*`.
- **Standard APIC refinement repeated.** The three 36-second runs yielded
  peak marker-energy ratios of 3.518, 5.703, and 1.627 for 0.50 m / 25 ms,
  0.50 m / 12.5 ms, and 0.25 m / 12.5 ms, respectively. The coarse half-step
  failed the acceptance limit. Its timestamp, probe, speed, energy, and
  per-sample pass fields exactly matched the saved pre-consolidation run.
  The survey's `--require-packet-bounds` option now exits unsuccessfully
  for failed or missing bound evidence. It was checked against both
  passing cases and the failing case.
- **Focused sanitizers passed.** Eight ASan/UBSan checks through APIC rest,
  RT0, subcell pressure, the seam, replay, spray, and shelf pressure work
  passed. Logs and packet data are under `build/solver-consolidation`.

## Reproduce the acceptance check

```sh
cmake --build --preset headless-release --target flip_packet_study
mkdir -p build/solver-consolidation
for level in coarse half-step fine; do
  OMP_NUM_THREADS=4 build/headless-release/flip_packet_study "$level" apic reference \
    > "build/solver-consolidation/shared-$level.csv"
done
python3 tools/coupling_survey.py --require-packet-bounds \
  --packet build/solver-consolidation/shared-coarse.csv \
  --packet build/solver-consolidation/shared-half-step.csv \
  --packet build/solver-consolidation/shared-fine.csv
```

The command currently reports the coarse half-step failure. The open work is
the shared APIC interface and transport error, LBM driver parity beyond the
shared kernels, and physical acceptance of the exchanges between solvers.

## Review follow-up

- **Hardened the wet–air seam lookup.** The left owned slab must include the
  neighboring ghost column. Reject a grid missing it before writing the
  prescribed seam flux. The regression also checks that rejection leaves
  that flux untouched.
- **Hardened the acceptance reader.** Each probe must contain each sample
  on the 36-second timestep grid. Per-case bound flags must agree across
  probes at the same time. The reader rejects both a failure hidden by
  missing samples in the first probe and conflicting flags at one sample.
- **Measured a pressure-head error at still water.** In a manufactured
  three-dimensional flat pool, infer the atmospheric surface from
  `wet_cell_centre_y + pressure / g`. At 0.5 m spacing a prescribed 2 m
  depth gives an inferred height of 2.250 m even though peak marker speed
  is 0.0000024 m/s. At prescribed depths of 2.1 and 2.2 m the inferred
  height jumps from 2.250 to 2.532 m when a marker enters the next cell
  layer. The error at fixed subcell phase scales with grid spacing. The
  probe and results are in `build/solver-consolidation/flat-pressure.cpp`
  and `flat-pressure.csv`. This supplies an independent pressure target
  for the common free-surface reconstruction. It does not establish that
  correcting pressure geometry alone will fix packet energy drift.

- **Review checks complete.** After the review fixes, headless Release passed
  289 tests, Release with MPI and the viewer passed 318, and the focused
  sanitizer run passed nine. Four Python regressions passed for the packet
  acceptance reader, including missing and conflicting probe data.
- **Coverage run started for the consolidation.** The instrumented suite
  was built before the final seam-input guard and passed all 317 tests.
  Report generation initially failed because stale counters from the retired
  column and moved sources were still present. Quarantining artifacts absent
  from the current compile databases recovered the report at
  89.0% lines and 57.6% branches. The report used gcovr warning mode for
  suspicious hit counts. The final seam guard was checked separately under
  sanitizers. See `build/solver-consolidation/coverage-recovered.log`.
- **Broader sanitizer selection passed.** The combined APIC, split,
  multirate, LBM, Spray, mist, and shelf selection passed 133 cases and
  119,309 assertions. That binary preceded the final seam-input guard,
  which passed in the later nine-case focused run.

## Shared APIC pressure isolation

The serial flat-pool control used three grid spacings, five subcell depths,
and internal timesteps of 10 and 5 ms. It compared the full production APIC
step with manufactured inputs to the existing pressure projection. The
controls supplied exact signed distances, first with the deposited wet mask,
then with the wet mask derived from the same analytic surface.

- At 0.5 m spacing and 2.00 m depth, the deposited mask selected the correct
  top wet cell. The first air centre had negative signed distance, so the
  stencil fell back to one cell of pressure distance. Correcting signed
  distance reduced the inferred height from 2.25000 m to 2.00001 m.
- At 2.20 m depth, marker occupancy classified the cell centred at 2.25 m
  as wet. The production pressure implied a 2.53242 m surface. Supplying
  exact distance with the original mask made the reading worse at 2.75001 m.
  Deriving both fields from the same surface recovered 2.20000 m.
- Halving the timestep left the production bias essentially unchanged.
  The maximum height error over the manufactured mask-and-distance
  cases was 0.000015 m.

This isolates a spatial geometry error in still water. The common
reconstruction must supply a consistent wet mask and pressure distance.
The energy drift of a moving packet still depends on pressure geometry and
marker transport together. No production method changed in this pass.

Sources and results are in
`build/solver-consolidation/flat-pressure-isolation.cpp` and
`flat-pressure-isolation.csv`.

### Small reconstruction pass

The shared scatter owns both the mask and signed distance. Equal-step split
exchanges both, multirate restart copies both, and Chimera applies the same
scatter in its local frame. The wind coupling also uses signed distance as
a surface band. Candidate reconstructions must therefore supply a meaningful
distance in metres and preserve narrow-band, solid, and halo behavior.
The first candidate check uses the serial flat-pool probe and analytic
hydrostatic pressure before any production change.

The first candidate derived both fields from one scalar. It averaged the
six deposited MAC face weights at each cell and divided by the largest
such average in the neighboring block. On a uniformly sampled flat pool
the worst pressure-head error at 0.5 m spacing fell from 0.347 m to
0.0334 m. At 0.125 m spacing it fell from 0.0867 m to 0.00834 m.

The unequal-support control duplicated markers in one half of the same
flat pool. At a 2 m depth and 10 ms timestep the candidate drove
0.0240 m/s of marker motion. Production stayed below 0.000004 m/s and the
existing rest regression requires speed below 0.0001 m/s. The normalization
mistook a change in marker sampling for a surface change. This candidate
also did not establish that its scalar measures metric distance for wind
coupling. It was rejected before any production edit.

The next reconstruction must use a geometric estimate or account for
local particle volume independently of the deposited transfer weights.
It must pass both the analytic pressure-head check and the unequal-support
rest regression before packet or coupled validation. The probe sources and
CSV results are under `build/solver-consolidation/reconstruction-*`.

### Geometric reconstruction review

Astra tested a local 3-D reconstruction in which exposed faces provide
marker endpoints for a plane fit. The fitted triangles supply metric
distance, and the same geometry determines the mask. This stayed inside
the research harness under `build/`.

- Uniform flat sampling, duplicate markers, increased sampling density
  and rotated planes all passed the manufactured checks. Over 120 flat
  cases the largest pressure-head error was 0.021 mm. The six tilted
  and rotated cases stayed below 0.011 mm.
- Unequal thickness in the two outer marker layers gave 23.2 mm of
  pressure-head error and 0.001804 m/s peak speed, above the 0.0001 m/s
  rest limit. Each layer marker was at its midpoint. If the outer and
  inner layers have thicknesses $a$ and $b$, half the inter-marker gap
  is $(a+b)/4$ and the true outer offset is $a/2$. The same gap can
  therefore imply different surface locations.
- Supplying known layer thickness reduced that case to 0.00224 mm of
  head error and 0.00000174 m/s. Scalar volume can recover thickness
  when the tangential area is known. Anisotropic deformation may require
  additional geometric information.
- The existing minimum pressure-distance fraction independently caused
  45 mm of head error at a surface of 4.51 cells on the 0.5 m grid.
  Its stability role and pressure bias need a separate refinement check.

The geometry-only candidate remains a diagnostic. Before changing the
shared scatter, establish what marker support can be tracked consistently
through seeding, deformation, migration and replay. Check the full stencil
against split halos and voxel walls and retain a metric distance for wind
coupling. The original moving-packet failure remains open.

See `build/solver-consolidation/axis-probe/README.md` and `results.csv`
for the commands and measurements.

### Marker support and transport review

Astra recommends prototyping three material half-edge vectors per marker
inside the existing FLIP solver. Their projections give directional
support under shear and rotation. Volume alone cannot distinguish slabs
with the same volume and different thickness, and a symmetric tensor can
lose the sampling directions needed for the proposed surface fit.
Geometric support and represented liquid mass have separate roles.
Coincident samples can share geometric support. Splitting physical
markers must partition mass and momentum.

The transport check must come before adding persistent marker state.
The APIC gather recovered the imposed shear gradient, while the current
RT0 trajectories gave zero or twice the expected finite marker tilt
depending on grid phase. That phase dependence persisted over four
resolutions at fixed samples per cell. Updating the support vectors
from the gathered APIC affine gradient would move the vectors and
markers according to different velocity fields.

1. Use a serial manufactured strain, shear, crossing, and rotation
   probe to compare a grid-scale deformation update against the actual
   trajectories. Check volume, aspect ratio, and grid phase. Keep
   the production solver and marker formats as they stand during this test.
2. Once transport passes, audit initialization and missing support,
   split/MPI ghost and migration payloads, multirate replay and segmented
   advection, and rotated Chimera handoff. Rotate the vectors with the
   domain frame, and account for invalidated support at contact and SPH
   reentry. Validate stencil availability in halo and sparse regions.
3. Feed the verified support to the shared scatter for a single mask
   and metric pressure distance. Repeat flat, unequal-support, and
   coupled checks with the original packet limits. If marker transport
   cannot supply reliable support, evaluate a shared conservative
   Eulerian interface field as an alternative design.

Astra's lifecycle audit and serial strain and shear results are under
`build/solver-consolidation/support-transport/`. No production changes
were made. The ordinary half-step packet remains over the energy limit.

### Literature and reference implementation check

The following is an equation and source comparison. No new solver path
or reproduction benchmark was implemented for this check.

| Stage | Flowspan today | Published or reference method |
| --- | --- | --- |
| MAC APIC transfer | The affine particle-to-face velocity and trilinear derivative gather have the form of equal-mass MAC APIC in `src/flip/transfer.cpp`. The comparison applies to complete interior stencils. | Jiang et al. (2015), §6, equations 12–14. [APIC paper](https://math.ucdavis.edu/~jteran/papers/JSSTS15.pdf) |
| Marker motion | APIC uses RK4 with a cellwise normal-face interpolation whose divergence equals MAC divergence within a cell. The tangential velocity can jump across a cell face. The APIC gather still uses the trilinear stencil. | The APIC paper specifies transfer equations, with incompressibility handled separately. The MantaFlow APIC example uses RK4 and explicitly extrapolates MAC velocities. [APIC paper](https://math.ucdavis.edu/~jteran/papers/JSSTS15.pdf) · [MantaFlow APIC example](https://github.com/tum-pbs/mantaflow/blob/master/scenes/apic01_simple.py) |
| Free surface and pressure | The shared scatter marks occupied cells and independently constructs a nearest-marker sphere field. The ghost-fluid pressure stencil uses a fractional distance, with a full-cell fallback for inconsistent signs. | MantaFlow's FLIP example also combines particle occupancy and a union-of-spheres level set. Its complete sequence includes velocity extrapolation and particle resampling, and its ghost-fluid safeguards differ. The example is a useful comparison for the current solver, with no evidence yet that it meets Flowspan's pressure-head and packet limits. [MantaFlow FLIP surface example](https://github.com/tum-pbs/mantaflow/blob/master/scenes/flip02_surface.py) · [MantaFlow pressure kernel](https://github.com/tum-pbs/mantaflow/blob/master/source/plugin/pressure.cpp) |
| Material half-edge vectors | Proposed in research; absent from the solver. | Convected particle domain interpolation (CPDI) tracks deformed particle domains in MPM. It supplies precedent for tracking the shape but does not establish a FLIP atmospheric-pressure boundary method. [Sadeghirad, Brannon and Burghardt (2011)](https://doi.org/10.1002/nme.3110) |

A particle level set is an established way to give the interface its own
state. It advects a grid level set and uses Lagrangian markers to correct
under-resolved regions. Geometric VOF carries liquid fractions and advects
them conservatively by face fluxes. Both provide information that an
instantaneous unlabelled marker cloud lacks. Anisotropic kernel surface
extraction is another established method for rendering, with pressure and
stability still requiring separate verification. [Enright et al. (2002)](https://doi.org/10.1006/jcph.2002.7166) · [Roenby et al. (2016)](https://arxiv.org/abs/1601.05392) · [Yu and Turk](https://faculty.cc.gatech.edu/~turk/my_papers/particle_surfaces_tog.pdf)

Benchmark the current sequence against the MantaFlow reference before
changing marker storage. Start with matched flat-pool head and moving
shear tests, including grid phase, and isolate velocity extension,
interface representation, and particle maintenance. Keep the original
packet as an acceptance test. If a moving interface field is needed,
baseline a published particle level set or geometric VOF method before
pursuing custom half-edge reconstruction. Conservation through the coupled
callers still requires a separate check.

## Re-evaluation and close-out (2026-12-29)

- **Structural consolidation is separated from open numerical research.**
  Steps 1, 2, 4, 5, and 6 (structural ownership) achieved their goal of
  retiring the closed-column fork and unifying solver ownership. Ocean
  ownership was part of the historical consolidation exploration and is now
  deferred to [docs/TODO.md](../TODO.md) (there is no `ocean_core` target on
  `main`). Step 3 (the closed-tank `0.5 m / 12.5 ms` APIC energy-drift
  defect) is decoupled from consolidation so it no longer blocks clean branch
  integration.
- **Custom material half-edge vectors are rejected.** Under the
  Standard-Method-First Gate in [AGENTS.md](../../AGENTS.md), Flowspan will
  not introduce unpublished Lagrangian shape-vector state into FLIP markers.
- **Bounded next step for APIC stability.** Evaluate standard published
  MAC APIC/FLIP stages (staggered trilinear advection vs. RT0, air velocity
  extrapolation, and standard ghost-fluid safeguards) within a strict
  two-probe budget against hydrostatic rest, unequal-support rest, and the
  36-second packet.
