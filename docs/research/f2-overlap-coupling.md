# F2 research on multirate coupling and overlapping grids

Start with two aligned FLIP grids, one fixed ownership surface, and the
existing two-column sampling overlap. Advance one side by $H$ and the
other by two steps of $H/2$. Keep F1 as the equal-timestep regression.
Treat a wider or actively solved overlap as a separate experiment if the
sampling overlap cannot meet the accuracy requirements.

## What the literature establishes

| Evidence | Implication for Flowspan |
| --- | --- |
| Mittal, Dutta and Fischer solve incompressible flow on actively overlapping grids with a multirate predictor–corrector and a flux compatibility correction before each local solve. Their companion analysis shows sensitivity to overlap, timestep ratio and corrector count in a model problem. [Multirate method](https://arxiv.org/pdf/2003.00347) · [Stability study](https://arxiv.org/abs/2010.00118) | Try prediction, resampling and correction at 1:2. Measure convergence and stability on our MAC projection before choosing a wider overlap or additional ratios. |
| Almgren and colleagues distinguish accumulated advective flux corrections from synchronization of projected velocities in adaptive incompressible flow. Borazjani and colleagues show why interpolation across overset grids can require a mass correction in the pressure solve. [Adaptive projection, §3](https://ccse.lbl.gov/Publications/almgren/abchw.pdf) · [Overset incompressible solver](https://pmc.ncbi.nlm.nih.gov/articles/PMC3699968/) | A matched volume ledger, local divergence, and end-time seam continuity are three separate checks. A final velocity overwrite can undo a local divergence constraint. |
| English and colleagues simulate free-surface water on overlapping Cartesian grids using a monolithic pressure projection. They identify conservative advection and a FLIP extension as future work. [Chimera Grids for Water Simulation](https://physbam.stanford.edu/papers/stanford2013-01.pdf) | The geometry has precedent. The paper supplies neither the independently stepped pressure protocol nor a conservative FLIP handoff. |
| AMReX distinguishes copied neighbour particles from owned particles and describes buffering near subcycled grid boundaries. [AMReX, §8.3](https://arxiv.org/abs/2009.12009) | Use the distinction in the particle protocol. A buffered handoff still needs a FLIP transfer and accuracy test. |
| preCICE waveform iteration lets independently stepped solvers evaluate exchanged data within a common time window. [Waveform iteration implementation](https://arxiv.org/abs/2511.07616) | Reuse Flowspan’s window and rollback concepts. Use a simple bounded correction loop first and consider acceleration if measured convergence warrants it. |

## Interface data and ownership

- **Samples** carry a world-space location, centering, physical time, and
  liquid validity. Sample MAC face components at their own locations. Start
  with aligned copies in space and low-order interpolation in time. Treat
  wet/dry state as a separate mask with a defined sampling policy.
- **Exchange totals** use one oriented face area and a shared window.
  With a normal pointing left to right, the volume transfer per face is
  $Q=\sum_j A_f u_{n,j}\Delta t_j$ in cubic metres. The coarse face's
  interval-average normal velocity is $Q/(A_f H)$. Record the two
  participants' actual transfers separately and check that their outward
  totals cancel. Keep advected momentum and pressure impulse separate.
  Check endpoint velocity continuity independently of these totals.
- **Particle ownership** is unique. Ghost samples can contribute to local
  stencils without advancing or publishing the donor particle. A trial
  crossing records a stable ID, crossing time, and carried state. Define
  which local stage consumes the arrival and how the remaining trajectory
  is advanced. A receiver must only advect time the donor has not already
  advanced. Start with an analytic crossing between substep times and
  compare timed delivery with any proposed buffered handoff before choosing
  a production rule.

## Pressure correction to test

Start with a fully wet box and a manufactured boundary history. On a unit
square, sample the streamfunction $\psi=a(t)\sin(\pi x)\sin(\pi y)$
at corners. The staggered discrete curl gives a divergence-free velocity
with zero wall-normal flow and flow in both directions across the seam.
Extrude it with zero velocity normal to the plane and add a manufactured
pressure gradient to construct the tentative field. Start by supplying the
exact seam history, then replace it with the predicted and corrected history.
Check compatibility of imposed boundary fluxes **at each local solve** on every
fully closed wet component with velocity boundary data. Its net outward flux
must vanish. Choose a consistent pressure gauge in an unanchored component.
A free-surface pressure boundary changes this constraint. Apply corrections
to the shared interface history so independently repaired traces cannot
disagree on the transfer.

Compare the normal pressure traction reconstructed on **the same surface**,
using the appropriate temporal average or impulse. Test a relaxed
predictor–corrector which updates the shared history from the projection
mismatch and replays both trial states. Measure the residual and use a
bounded retry with a shorter window. Derive and test the update sign on the
manufactured problem before using it in the wave case.

The current pressure stencil stores a scaled value. Its face update is
$u\gets u-h\Delta p$, where $\Delta p$ is a neighbour difference of stored
values. Matching $u\gets u-\frac{\Delta t}{\rho h}\Delta P$ gives
$P/\rho=p h^2/\Delta t$ up to the pressure gauge. Export physical pressure,
specific pressure, or a labelled impulse. Comparing raw $p$ at two timesteps
will introduce a spurious mismatch. Likewise, pressure impulse already
accounted for by projection must be included only once in the momentum
balance. Compare the traction residual at the temporal resolution both
participants represent. A coarse interval average cannot certify both
fine-step endpoint values. [Split projection](../../src/flip/split/projection.cpp)

## Verification before adding another solver

1. On fixed wet masks, reproduce constant and linear boundary fields at the
   MAC sample locations. Verify zero flux at rest and compatible nonzero
   local flow with zero net flow on a closed wet component. Include an
   incompatible case that rejects before commit.
2. Force a marker to cross between substeps in each direction. Verify unique
   ownership, time advanced, and carried state. Force rejection after a
   crossing and replay against a clean run, including clocks, pressure
   history, marker IDs, and pending transfers. Exercise arrivals just before,
   at, and after the half step. Reject or shrink if a trajectory and its
   sampling stencil leave the valid donor region. Measure marker transport
   separately from Eulerian flux because marker volume is quantized.
3. Run rest and both wave launches with each side taking the fine steps.
   Preserve the equal-step F1 tests. Compare several exchange window sizes
   at matched physical times against a time-refined unsplit control. Report
   divergence, seam flux and impulse residuals, reconstructed liquid volume,
   and probe amplitude and phase. Use a pre-wall-return interval to isolate
   seam reflection. Log corrector iterations, rejection count, and time per
   simulated second alongside accuracy.
4. Once the local fixture is stable, verify the same exchange under MPI.
   Compare F2 against equal stepping at matched accuracy before claiming a
   speedup.

## Path to Lattice Boltzmann

Latt, Chopard and Albuquerque demonstrate spatial coupling between staggered
finite differences and nodal Lattice Boltzmann in Poiseuille flow. The
continuum-to-kinetic direction reconstructs equilibrium and nonequilibrium
populations from macroscopic fields. Transient hybrid work also tests
overlapping continuum and kinetic regions on single-phase flows. These
studies give us a reference for the adapter and benchmark choices. They
leave the FLIP free-surface and marker transfer problem open.
[Latt et al.](https://arxiv.org/abs/physics/0511243) · [Transient hybrid study](https://www.sciencedirect.com/science/article/pii/S1877750316300114)

Keep lattice-to-world unit conversion, reference pressure and density,
population reconstruction, and collision/streaming phases inside the future
LBM adapter. Allow physical velocity and, where the solver supports it,
traction or stress to be sampled in the overlap. Keep mass and momentum
transfer on the shared ownership surface. Validate a fully wet Couette or
Poiseuille case first, then a transient vortex, before adding a liquid
surface. Free-surface LBM also tracks liquid fraction and cell mass, which
requires a phase-volume conversion with FLIP. [Free-surface LBM coupling
example](https://pmc.ncbi.nlm.nih.gov/articles/PMC8374340/)
