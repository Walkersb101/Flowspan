# Research priorities

> **Work-order note:** [docs/TODO.md](../TODO.md) is the authoritative
> execution order for active development. The supporting investigations below
> (preCICE comparison, spatial mapping fixtures, GPU/DLPack, HDF5/openPMD
> restart, and 1D fluid–solid coupling) are **deferred background studies** to
> consult when their corresponding milestone becomes active.

## Current work — coupling independent fluid simulations

Follow the [active milestones](coupling-roadmap.md). First test
a permeable join between two FLIP domains against an unsplit tank. Prioritize
agreement between local pressure solves, conservative transport and wave
reflection. Verify the interface across two processes before studying unequal timesteps, nonmatching grids and different
fluid methods in that order.

## Supporting investigations

Use the studies below as needed. The split-tank experiment is the first
acceptance test. Library comparisons and piston work can wait.

## 1. Time windows, exchange and rollback

Compare the in-process implementation with preCICE using the same two
subcycling participants, prescribed exchange, explicit feedback and implicit
feedback. Use a linear spring problem with an analytical solution. Sweep the
window size and stiffness. Record solution error, momentum drift, residuals,
iteration count, runtime and checkpoint bytes. Force a rejected window and
check that replay from the accepted boundary reproduces the result.

Specify the timestamp or interval for every exchange. Distinguish an
instantaneous value, an interpolated history and a time-integrated impulse.
Keep trial state private until acceptance. Use preCICE as the comparison for
spatial coupling and FMI as a separate candidate for external models with
state restore and early-return capabilities.

[preCICE time interpolation](https://precice.org/docs/couple-your-code/advanced/waveform/),
[preCICE iteration checkpoints](https://precice.org/couple-your-code-implicit-coupling),
[FMI 3.0.2](https://fmi-standard.org/docs/3.0.2/)

## 2. Spatial mapping

Build fixtures for particle-to-face sampling and deposition, followed by two
nonmatching interfaces. Check constant-field reproduction for interpolation,
the sum of deposited impulse for conservation, and the discrete work identity
when mapping paired forces and velocities. Test boundaries and coordinate
transforms. Record where each sample lives, its units, the extent of valid
data and which participant owns the associated material.

[preCICE mapping constraints](https://precice.org/docs/configuration/basics/mapping/)

## 3. Device and ownership requirements

Benchmark staggered sampling, irregular deposition, exchange and checkpoint
copies on representative workstation grids and particle counts. Compare the
existing OpenMP path with one GPU implementation at matched error. Record
transferred bytes, end-to-end step time and peak memory. Use the measurements
to decide where borrowed views need device identity, lifetime guarantees and
stream synchronization. Evaluate DLPack at the interoperability boundary.

[DLPack](https://dmlc.github.io/dlpack/latest/)

## 4. Restart and cinematic output

Prototype an HDF5 restart at an accepted coupling boundary. Compare a
continuous run with a restored run, interrupt a write, and verify that the
previous checkpoint is still readable. Test openPMD for inspecting staggered
field components and particle records. Separately round-trip a Blender volume
sequence and verify origin, scale and frame-to-time conversion. Record
dependency versions, packaging and redistribution requirements before adoption.

[HDF5](https://www.hdfgroup.org/solutions/hdf5/),
[openPMD mesh metadata](https://www.openpmd.org/openPMD-api/classopen_p_m_d_1_1_mesh.html),
[Blender volume import](https://docs.blender.org/api/current/bpy.ops.object.html#bpy.ops.object.volume_import)

## 5. Later fluid–solid coupling

Investigate a liquid interacting with a rigid body constrained to translate
along one axis. Start from prescribed boundary motion, then assess two-way
pressure traction. Select published benchmarks with reference displacement,
force or added-mass behavior. Compare explicit and implicit exchange as body
mass and window size vary. Track fluid/body impulse and wall reaction.
Use the findings to choose the required moving-boundary representation,
traction integration and rollback state before introducing a general rigid-body
dependency.
