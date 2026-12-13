# FlipFluid engineering decisions

These recommendations address a C++23 workstation engine with headless simulation and Blender authoring. Each linked investigation includes a build-or-adopt assessment, assumptions, sources and a proposed test. Effort estimates overlap and describe the scope in each record. They are unsuitable for summing into a project schedule.

## Start with two independent fluid simulations

Follow the [active milestones](COUPLING_MILESTONES.md). Pass a wave across
two separately solved FLIP domains and back. Compare with an unsplit tank,
then verify two-process execution before introducing independent timesteps, different resolutions and a second
fluid method. Keep the [piston results](COUPLING_VERIFICATION.md) for later
fluid–solid work.

## Decisions by investigation

### Architecture and coupling

| Assessment | Recommended scope |
| --- | --- |
| [R01 · Participants](decisions/R01.md) | Compose C++ participants from capabilities. Let each own its state and declare what it exchanges. |
| [R02 · Coupling infrastructure](decisions/R02.md) | Own the in-process loop. Evaluate preCICE for external spatial solvers and FMI for packaged dynamic models. |
| [R03 · Coupling methods](decisions/R03.md) | Start with explicit exchange. Iterate only feedback groups that require it, with measured convergence. |
| [R04 · Multirate stepping](decisions/R04.md) | Own synchronization windows and local step limits. Consider SUNDIALS within a suitable participant. |
| [R05 · Dependencies](decisions/R05.md) | Own the dependency graph and schedule coarse independent work within a single thread budget. |
| [R06 · Transactions](decisions/R06.md) | Own snapshot, replay and atomic publication of accepted results. |
| [R07 · Conservative transfer](decisions/R07.md) | Own paired exchange operators. Check integrated impulse, torque and discrete work separately. |
| [R08 · Quantities](decisions/R08.md) | Own field semantics, frames, units and sign conventions. Trial mp-units at boundaries. |

### Simulation tools

| Assessment | Recommended scope |
| --- | --- |
| [R09 · Grid geometry](decisions/R09.md) | Retain the dense staggered grid. Specify face placement, origin and spacing independently of the FLIP box. |
| [R10 · Particle attributes](decisions/R10.md) | Retain contiguous component arrays and add typed attributes for models that need them. |
| [R11 · Sampling](decisions/R11.md) | Own interpolation and deposition together so the same weights can preserve discrete work. |
| [R12 · Sparse volumes](decisions/R12.md) | Use OpenVDB for optional interchange. Measure sparse sampling before taking on NanoVDB. |
| [R13 · Refinement](decisions/R13.md) | Test a fixed 2:1 patch at a real resolution bottleneck. Evaluate AMReX for dynamic refinement after seam tests. |
| [R14 · Neighbors](decisions/R14.md) | Build regular bins for fixed-radius queries as needed. Evaluate nanoflann for nearest neighbors. |
| [R15 · Moving boundaries](decisions/R15.md) | Own wall velocity and pressure conditions. Begin with analytic geometry and add validated mesh conversion. |
| [R16 · Geometry](decisions/R16.md) | Trial Geogram for offline mesh Booleans and compare difficult cases with exact CGAL operations. |
| [R17 · Collision](decisions/R17.md) | Keep collision response in the engine. Benchmark Embree for mesh queries and test continuous motion separately. |

### Numerical infrastructure

| Assessment | Recommended scope |
| --- | --- |
| [R18 · Linear algebra](decisions/R18.md) | Keep the engine's storage types and use Eigen privately for difficult decompositions and reference solutions. |
| [R19 · Iterative solvers](decisions/R19.md) | Compare matrix-free preconditioned conjugate gradients with the existing red-black SOR on identical pressure systems. |
| [R20 · Multigrid](decisions/R20.md) | If pressure dominates, include AMGCL in that comparison. Count hierarchy rebuilds and memory as the surface moves. |
| [R21 · Time integration](decisions/R21.md) | Use SUNDIALS within stiff models where needed. Reserve PETSc for large problems needing its solver infrastructure. |
| [R22 · Spectral methods](decisions/R22.md) | Use PocketFFT for an eligible CPU problem. The moving free-surface mask prevents a direct FFT projection here. |
| [R23 · Discrete operators](decisions/R23.md) | Own staggered divergence, pressure gradient and boundary contributions. Verify the same operators across solvers. |

The pressure comparison should include a completely enclosed liquid component. Enforce flux compatibility and fix its constant pressure mode before applying conjugate gradients. Compare post-projection divergence directly because each library can use a different residual norm.

### Performance and hardware

| Assessment | Recommended scope |
| --- | --- |
| [R24 · CPU execution](decisions/R24.md) | Keep OpenMP. Profile independent work before adding a second task runtime. |
| [R25 · SIMD](decisions/R25.md) | Use compiler vectorization and OpenMP SIMD. Trial Highway only for a measured bottleneck. |
| [R26 · GPU backend](decisions/R26.md) | On a supported NVIDIA workstation, compare a complete device-resident CUDA step against CPU at matched error. Consider HIP for AMD. |
| [R27 · Portability](decisions/R27.md) | Compare Kokkos with the native path when multiple target backends justify the investment. |
| [R28 · Device data](decisions/R28.md) | Own buffers and define borrowed-view lifetimes and synchronization. Add DLPack for a specific client. |
| [R29 · Kernel prototyping](decisions/R29.md) | Use Warp or Taichi for isolated research when iteration speed matters. Keep the core usable without a Python runtime. |
| [R30 · Distributed execution](decisions/R30.md) | Verify two MPI ranks on the split tank after F1. Defer multi-GPU work. |

A GPU test must include irregular particle scatter, projection, the cost of snapshots at the intended frequency, and any required readback. Keep a CPU path for checking conservation and deterministic ordering. No GPU speedup is assumed.

### Physical models

| Assessment | Recommended scope |
| --- | --- |
| [R31 · PIC, FLIP and APIC](decisions/R31.md) | Keep FLIP and PIC. Trial APIC for rotating motion with boundary and reseeding checks. |
| [R32 · Smoke and fire](decisions/R32.md) | Build a gas participant on the shared grid. Include clear air in projection and label stylized fire assumptions. |
| [R33 · SPH](decisions/R33.md) | Use an isolated SPlisHSPlasH comparison if meshless shots justify a second liquid method. |
| [R34 · Lattice Boltzmann](decisions/R34.md) | Defer until a concrete workload benefits after accounting for the number of steps per simulated second. |
| [R35 · Material point method](decisions/R35.md) | Build a nodal MLS-MPM participant for bulk sand or large deformation when those shots are scheduled. |
| [R36 · Rigid bodies](decisions/R36.md) | Implement one-axis motion locally. Evaluate Jolt for articulated props, stacks and frictional contact. |
| [R37 · Deformable solids](decisions/R37.md) | For fixed-topology elastic parts, scope a small tetrahedral model. Compare Chrono if contact becomes central. |
| [R38 · Multiphase interfaces](decisions/R38.md) | Verify liquid–air curvature and surface tension before resolving a second fluid. |
| [R39 · Fluid–structure interaction](decisions/R39.md) | Own boundary velocity, pressure traction and equal-and-opposite impulse. Verify an immersed sphere after the planar piston. |
| [R40 · Thermal transport](decisions/R40.md) | Start with enthalpy and equal-density phase change. Track latent heat explicitly. |
| [R41 · Secondary effects](decisions/R41.md) | Start with visual spray, foam and bubbles. Physical droplet transfer requires debiting the parent liquid's mass and momentum. |

Choose new participants by the next scene. Smoke exercises field reuse, sand exercises material history, and rigid props exercise contact. Building all three at once would make errors in the coupling layer harder to isolate.

### Persistence and production

| Assessment | Recommended scope |
| --- | --- |
| [R42 · Restart](decisions/R42.md) | Store versioned, accepted checkpoints in serial HDF5. Test interrupted publication before optimizing throughput. |
| [R43 · Scientific data](decisions/R43.md) | Test openPMD with an independent reader for staggered components, units and sample times. |
| [R44 · Scenes](decisions/R44.md) | Own a versioned JSON manifest and validate both its shape and physical compatibility. |
| [R45 · Volumes](decisions/R45.md) | Export OpenVDB sequences for volumetric rendering. Check scale, transforms and playback time. |
| [R46 · Liquid surfaces](decisions/R46.md) | Own particle-to-field reconstruction. Trial OpenVDB meshing on splashes, thin sheets and wall contact. |
| [R47 · Geometry caches](decisions/R47.md) | Start with Alembic Ogawa for changing surfaces. Verify velocities and ID handling in the intended Blender version. |
| [R48 · Blender](decisions/R48.md) | Have a Python extension submit scenes to a headless C++ worker and import published caches. |
| [R49 · Cache reuse](decisions/R49.md) | Track dependencies and restart feedback groups together. Reuse upstream results for independent downstream edits. |

For example, changing the spray shader should reuse the entire bake. Changing a one-way spray emission rule should reuse liquid history if the cached inputs are sufficient. Changing the mass of a two-way coupled prop requires replaying both liquid and prop from a compatible checkpoint before the change.

### Verification and software engineering

| Assessment | Recommended scope |
| --- | --- |
| [R50 · Numerical verification](decisions/R50.md) | Own the headless reference cases, conservation checks and refinement tests. Use experimental comparisons for physical validation. |
| [R51 · Scientific inspection](decisions/R51.md) | Export optional VTK XML for ParaView and preserve native MAC face locations. |
| [R52 · Profiling](decisions/R52.md) | Own the regression harness. Use opt-in Tracy and add Google Benchmark or Nsight when the workload calls for them. |
| [R53 · Packaging](decisions/R53.md) | Keep CMake, pin dependencies, and test headless release archives on clean machines. |
| [R54 · Redistribution](decisions/R54.md) | Inventory the files and linked libraries each package ships. Resolve project licensing and verify the pinned dependency terms before release. |
| [R55 · Plugins](decisions/R55.md) | Start with source-built adapters and a versioned job and cache contract. Revisit a native ABI when measurements justify it. |

The records are source-based assessments. Implementation effort is estimated, and the proposed benchmark and integration results remain to be measured.
