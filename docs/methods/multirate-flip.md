# Multirate FLIP coupling

The in-process F2 driver advances two FLIP domains on the existing aligned
split tank. Each participant supplies a positive maximum timestep in seconds.
It divides the requested window into its own equal substeps. The two counts
are independent. For example, two and three local steps give a 3:2 timestep
ratio and four advection intervals. The union of the local step boundaries
defines those intervals.

## Shared seam history

The interface normal is positive x. Each seam face has one prescribed
normal velocity for the window. Both sides integrate the same trace using
their own step durations, so their prescribed volume transfers agree up to
rounding. The reported volume mismatch compares the two integrals.

Particle deposition uses the current owned markers and the peer's overlap
samples. F2 and the independent control use the same deposited-mass
projection. F2 restricts the pressure solve to owned cells and treats the
seam normal velocity as prescribed. Each side reconstructs its pressure at
the seam from the adjacent center pressure and half of the face's
resistance. For the left side, the reconstructed specific pressure is

$$
p_{\Gamma,L} = p_L +
\frac{h w_f}{2\bar w\,\Delta t_L}(u^*_{L,f} - u_{\Gamma,f}).
$$

The right side uses the opposite sign. The face weight is $w_f$ and both
sides use the same reference mass $\bar w$ from the window start. Dry cell
centers have zero pressure, consistent with the unsplit stencil. With
synchronized deposition and an exact shared velocity, equating these two
traces recovers the unsplit face correction. The manufactured tests
check this with wet cells on both sides and with air on one side.

The corrector relaxes the shared normal velocity using the time integral
of the trace difference. Bounded Aitken relaxation improves iteration
speed. The stopping test uses the maximum over faces of the absolute
window-averaged pressure jump, with a default tolerance of 0.0015 m²/s²
(configurable on both `advance` and `advance_with_retry`). Its units
and tolerance stay fixed as the window shrinks. The union intervals
provide quadrature when the two substep schedules do not coincide.
Pressure impulse is estimated over wet/wet faces at the tank's unit
density. Marker transport momentum is tallied separately per unit marker
mass.

When either subdomain is fully wet (sealed by impermeable walls on its
five outer sides), incompressibility constrains the seam normal velocity
to zero net flux ($\sum_{f \in \Gamma} u_{\Gamma,f} = 0$) and leaves the
sealed subdomain's pressure determined only up to an additive constant.
That constant offset is the Lagrange multiplier of the zero net-flux
constraint. The driver enforces zero net flux on the shared seam velocity
(absorbing single-precision rounding residual so the double-precision sum
vanishes), removes the unweighted seam mean from the window-integrated
pressure jump before evaluating the residual and velocity update, and
aligns the accepted pressure fields and integrated pressure impulse to a
common gauge (global zero-mean when both domains are sealed, or anchored
to the open peer's air pressure when only one domain is sealed). If a
domain becomes sealed mid-window on a later substep, the driver switches
to the zero-flux subspace and restarts the iteration cleanly.

For grid-to-particle transfer, hold the latest donor velocity increment
in the overlap and scale it by the recipient timestep divided by the
donor timestep. This is a first-order time approximation. F2 omits
extrapolation on both grid passes, as the independent weighted control
does.

## Trial ownership and retry

The first trial uses the previous accepted left-side seam velocity, or zero
after reset. Window-start particle deposition, reference mass, and initial
sealed status depend only on the accepted state and are prepared once per
window. Each correction restarts from those prepared buffers and caches
each substep's kinematic pressure within the current window to warm-start
conjugate gradients on subsequent iterations while keeping every window
independent for exact replay. Each domain performs its FLIP velocity updates
at its own step starts. The configured FLIP weight is retention over a
reference step of 1/240 s. For a local step of length $\Delta t$, the weight
is $r^{\Delta t/(1/240\,\mathrm{s})}$. This keeps the nominal PIC damping rate
constant when the window or local step counts change. The unsplit
comparison uses the same retention law. Both sets of particles advect to the next union boundary. Crossing
times are computed along those trajectories, and receiving domains get the
carried state at the boundary. A received marker's ballistic segment has
already been advanced and is counted once. Stable IDs preserve deposition
order. The next velocity update occurs when the receiving domain starts a
local substep.

The driver publishes both domains and the clock when the interface residual
passes. The window helper can retry up to three shorter windows after the
initial attempt. It halves the requested window and both timestep limits
together and reports the duration that was actually accepted.

## Scope and remaining validation

F2 runs in process on the fixed split tank. The equal-timestep F1 driver
remains the exact-match reference and MPI entry point. Both fully wet
(sealed) and half-sealed coupled configurations enforce zero net seam flux
and align local pressure gauges to a common datum.

The focused tests cover independent schedules, prescribed divergence-free
flow, fully wet and half-sealed coupled flows, mid-window sealing, equal-step
tolerance convergence, marker ownership at crossings, and rejection followed
by exact replay. The moving-wave runner measures both column-maximum and
continuous marker-volume surface height against a time-refined unsplit
control. The [F2 wave verification](../verification/multirate-wave.md) records
full in-process wave runs with non-integer ratios, the peak-error and
tolerance-plateau analysis, fully wet refinement, and runtime measurements.
MPI transport for unequal steps remains a separate validation goal. A trial
can still exhaust its correction and retry budget if the wet mask oscillates
sharply across iterations.
