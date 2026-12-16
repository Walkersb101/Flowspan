# Coupling independent fluid simulations

F1 and the local two-rank F1b checks are verified. The two-host F1b
check is pending. F2 adds independent local timesteps to the coupled tank.
See [verification results](../verification/split-tank.md) for the measured
seam errors and communication costs.

**First deliverable — a wave travels from simulation A into simulation B,
reflects off the far wall and returns to A.** Compare it with the same wave
in one uninterrupted tank. The join should be invisible in the flow and in
the measurements within the agreed numerical tolerance.

Start with two instances of FLIP simulating the same liquid. This isolates
errors introduced by coupling. Each instance owns its domain, particles,
grid, pressure solve, history and clock. Each advances locally using boundary
data from its neighbour. Only the coupling driver coordinates exchanges and
acceptance. The two domains solve the same discrete pressure equations as the
unsplit tank. Neither rank assembles the whole grid.
Both instances can initially run in one process.

## F1. Pass a wave across a split tank and back

Split a rectangular tank vertically on matching grid faces. Start with the
same cell spacing and timestep on both sides. Use a free surface with a
small raised region on the left. Keep the disturbance away from the join
initially. Generate one initial state in world coordinates and partition it
so the unsplit control starts with exactly the same particles and velocities.

1. **Open the internal boundary.** Keep physical walls on the outside.
   Exchange the neighbouring samples needed for classification, transfer,
   projection and interpolation. Give shared faces one owner. Check a flat
   resting pool first. The join must neither drain the pool nor generate flow.
2. **Connect the local pressure solves.** Give each cell the same red
   or black colour as in the unsplit grid. Exchange the red boundary source once
   and reproduce red updates locally from two layers of black pressures.
   Exchange black pressures after each sweep and use the maximum residual
   across both domains. Compare wet face velocities before synchronization. The left
   domain publishes the shared value. Treat dry faces as free surfaces.
3. **Move material in both directions.** Hand each crossing particle and its
   carried state to the receiving domain exactly once. Ghost copies support
   stencils only. Verify a known crossing in each direction, including a
   particle landing exactly on the join. Track signed volume flux, advected
   momentum and pressure impulse separately. Avoid adding a second momentum
   update for transport already represented by the particles.

**Review gate.** Plot surface height at probes on both sides over the
outbound and return journeys. Compare arrival time, amplitude and spurious
reflection with the unsplit run. Check local divergence, cumulative volume
imbalance, unique particle ownership and total momentum including external
forces. Repeat with the initial disturbance on the right. A prescribed
inflow alone cannot pass this test because the receiving simulation must
influence the sender.

## F1b. Run the same tank in two processes

Keep the physics and timestep fixed. Give each process one domain. Start
with two local MPI ranks, then run one rank per machine. Use the same
pack and unpack routines for local tests and MPI. Keep MPI outside FLIP.
A domain may only inspect its own arrays and received data.

- Pack nearby particle samples on the sender for stencil support. Temporary
  ghost samples carry no ownership. Exchange owner face velocities and wet
  masks before the stages that consume them.
- During projection send interface values and reduce convergence errors.
  Identify the step, stage and iteration. Both ranks must agree to advance
  or fail together. Measure round trips as well as bytes per step.
- After advection, move crossing particles with all carried state. Use
  stable IDs in verification runs to check for duplicate or missing owners.

Repeat F1 on one and two hosts against the in-process result. Record
pressure exchanges, time waiting for neighbours, communication volume,
peak memory per rank and end-to-end time. Test larger tanks before claiming
speedup. Keep the ordinary headless build usable without MPI.

## F1c. Define physical quantities for solver exchange

Define SI quantities, a shared coordinate frame and clock, and a pressure
datum. Distinguish instantaneous samples from integrated transfers. Test
the mapping from scaled FLIP pressure across different timesteps, grid
spacings and densities. Compatible peers may bypass SI conversion and exchange native buffers.
Verify that F1 still matches the unsplit tank.
See [interface quantities](../methods/interface-quantities.md).

## F2. Let each simulation choose its timestep

The [in-process F2 implementation](../methods/multirate-flip.md) supports
independent schedules, deposited-mass projection matching the unsplit control,
common-gauge zero-flux coupling for fully wet and half-sealed domains, and
configurable interface tolerances. The
[wave verification](../verification/multirate-wave.md) records non-integer-ratio
refinement, the column-maximum peak-error and stopping-tolerance analysis,
fully wet multirate convergence, and performance measurements. In-process F2
numerical checks are complete; multirate MPI transport remains open as the
distributed validation step. See the [F2 overlap research](f2-overlap-coupling.md)
for numerical precedents.

Repeat F1 with A taking one step and B taking two per exchange window,
then swap roles. Each solver chooses local steps up to the common end time.
Specify when boundary samples are valid and how crossings reach the neighbour
during substeps. Compare integrated fluxes and impulses over the same interval.
Do not equate a final velocity sample with a window average.

Start from the existing [window helper](../../include/sync/time_window.hpp).
Its single initial exchange cannot by itself enforce end-of-window agreement.
Keep trial transfers private. If interface iteration fails, restore both
clocks, solver histories and pending transfers, then retry a shorter window
with bounded retries. Force rejection after a crossing and compare replay
with a clean run. Check that wave errors decrease as windows shrink.

## F3. Couple coarse and fine domains

Refine one side by a factor of two in each dimension. Verify that constant
fields survive mapping and that the signed sum of fine-face volume fluxes
balances the coarse face. Check momentum transport and pressure work across
the join. Repeat the wave in both directions against uniform coarse and fine
references. Report reflection, conservation error and cost at matched accuracy.

## F4. Couple different fluid methods

Choose a second fluid solver that can reproduce the wave independently.
Replace one FLIP participant and repeat F1 before combining unequal steps
and grids. Exchange physical boundary data in world units. Keep conversions
between particles and the other solver's representation local to the adapter.
Require bidirectional mass and momentum transfer without exposing either
solver's internal arrays to the other.

## Evidence at every milestone

Set tolerances before evaluating the coupled case using the resting solution,
known crossing tests and unsplit refinement studies. Measure liquid volume
independently of marker count. Keep headless regressions and check thread
consistency. Follow [AGENTS.md](../../AGENTS.md) for builds and sanitizers.
Record matched commands, hardware, solver settings, accuracy, median runtime
and spread per simulated second. Include exchange, iteration and retry costs.

Fluid–solid coupling remains a later track. Preserve the [piston and replay
results](../verification/piston.md). Different liquid materials and surface
tension are separate physical extensions.
