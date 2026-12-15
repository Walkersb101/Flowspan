# Flowspan documentation

## Running the software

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

## Research and planning

- [Coupling roadmap](research/coupling-roadmap.md) defines the milestones for
  independent fluid simulations.
- [Research priorities](research/priorities.md) lists supporting investigations.
- [Engineering decisions](research/decisions.md) indexes the assessments by
  subject. Each record has a stable ID and a descriptive filename.

## Verification records

- [Split tank](verification/split-tank.md) records seam accuracy, MPI
  verification and communication costs.
- [Piston and rejected windows](verification/piston.md) records the
  fluid–solid groundwork and its refinement results.
