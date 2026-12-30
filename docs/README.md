# Flowspan documentation

## Running the software

- [Docker CI](guides/docker-ci.md) covers the GitHub Actions runner on Rocinante.
- [Viewer](guides/viewer.md) covers controls and the scenario editor.
- [Wave benchmark](guides/wave.md) covers local and MPI runs, batch settings,
  and CSV plots.

## Numerical methods in the code

- [FLIP](methods/flip.md) describes the timestep, grid layout, transfers and
  parallel ownership.
- [Simulation primitives](methods/simulation-primitives.md) describes the
  shared field, lattice and particle representations.
- [Time windows](methods/time-windows.md) describes local advances, trial
  state and acceptance.

- [Interface quantities](methods/interface-quantities.md) defines F1c units,
  pressure semantics, and time conventions.

- [Multirate FLIP](methods/multirate-flip.md) describes F2 window scheduling,
  pressure correction, and particle ownership.

## Research and planning

- [Active TODO backlog](TODO.md) tracks deferred core solvers, couplings,
  preserved branches, and next milestones.
- [Coupling roadmap](research/coupling-roadmap.md) defines the milestones for
  independent fluid simulations.
- [Research priorities](research/priorities.md) lists supporting investigations.
- [Solver consolidation](research/solver-consolidation.md) records the
  solver-ownership consolidation and its close-out.
- [F2 overlap research](research/f2-overlap-coupling.md) compares numerical
  precedents and proposes tests for the multirate FLIP interface.
- [PLIC-VOF APIC free surface plan](research/plic-vof-apic.md) defines the
  staged conservative free-surface design for `flip_core`.
- [Engineering decisions](research/decisions.md) indexes the assessments by
  subject. Each record has a stable ID and a descriptive filename.

## Verification records

- [APIC wave verification](verification/apic-wave.md) records the monolithic
  APIC hydrostatic fix and open timestep-refinement energy study.
- [Unsplit reference resolution](verification/reference-resolution.md) isolates
  the FLIP energy amplification observed during the reference sweep.

- [Multirate wave](verification/multirate-wave.md) records F2 convergence
  and wave-probe error for unequal timesteps.

- [Split tank](verification/split-tank.md) records seam accuracy, MPI
  verification and communication costs.
- [Piston and rejected windows](verification/piston.md) records the
  fluid–solid groundwork and its refinement results.
