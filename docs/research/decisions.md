# Flowspan engineering decisions

These recommendations address a C++23 workstation engine with headless simulation and Blender authoring. Each linked investigation includes a build-or-adopt assessment, assumptions, sources and a proposed test. Effort estimates overlap and describe the scope in each record. They are unsuitable for summing into a project schedule.

> **Status note:** These R01–R55 records are historical source-based assessments. Where later work diverged (for example, adopting TOML scene configs or introducing LBM/SPH/Spray/Ocean targets), treat [AGENTS.md](../../AGENTS.md) and the [coupling roadmap](coupling-roadmap.md) as the authoritative statement of current ethos, solver boundaries, and engineering guardrails.

## Decisions by investigation

### Architecture and coupling

| Assessment | Recommended scope |
| --- | --- |
| [R01 · Participants](decisions/coupling/r01-participant-architecture-and-composition.md) | Compose C++ participants from capabilities. Let each own its state and declare what it exchanges. |
| [R02 · Coupling infrastructure](decisions/coupling/r02-multiphysics-coupling-infrastructure.md) | Own the in-process loop. Evaluate preCICE for external spatial solvers and FMI for packaged dynamic models. |
| [R03 · Coupling methods](decisions/coupling/r03-explicit-and-implicit-coupling-algorithms.md) | Start with explicit exchange. Iterate only feedback groups that require it, with measured convergence. |
| [R04 · Multirate stepping](decisions/coupling/r04-multirate-timestepping-and-scheduling.md) | Own synchronization windows and local step limits. Consider SUNDIALS within a suitable participant. |
| [R05 · Dependencies](decisions/coupling/r05-dependency-graphs-and-parallel-task-execution.md) | Own the dependency graph and schedule coarse independent work within a single thread budget. |
| [R06 · Transactions](decisions/coupling/r06-checkpointing-rollback-and-transactional-state.md) | Own snapshot, replay and atomic publication of accepted results. |
| [R07 · Conservative transfer](decisions/coupling/r07-conservative-exchange-between-representations.md) | Own paired exchange operators. Check integrated impulse, torque and discrete work separately. |
| [R08 · Quantities](decisions/coupling/r08-physical-quantities-units-and-dimensional-analysis.md) | Own field semantics, frames, units and sign conventions. Trial mp-units at boundaries. |

### Simulation tools

| Assessment | Recommended scope |
| --- | --- |
| [R09 · Grid geometry](decisions/geometry-and-fields/r09-dense-grids-staggered-grids-and-fields.md) | Retain the dense staggered grid. Specify face placement, origin and spacing independently of the FLIP box. |
| [R10 · Particle attributes](decisions/geometry-and-fields/r10-particle-storage-and-attributes.md) | Retain contiguous component arrays and add typed attributes for models that need them. |
| [R11 · Sampling](decisions/geometry-and-fields/r11-interpolation-sampling-and-deposition.md) | Own interpolation and deposition together so the same weights can preserve discrete work. |
| [R12 · Sparse volumes](decisions/geometry-and-fields/r12-sparse-grids-and-volumetric-data-structures.md) | Use OpenVDB for optional interchange. Measure sparse sampling before taking on NanoVDB. |
| [R13 · Refinement](decisions/geometry-and-fields/r13-adaptive-mesh-refinement-and-nested-domains.md) | Test a fixed 2:1 patch at a real resolution bottleneck. Evaluate AMReX for dynamic refinement after seam tests. |
| [R14 · Neighbors](decisions/geometry-and-fields/r14-spatial-hashing-and-neighbour-searches.md) | Build regular bins for fixed-radius queries as needed. Evaluate nanoflann for nearest neighbors. |
| [R15 · Moving boundaries](decisions/geometry-and-fields/r15-signed-distance-fields-and-moving-boundaries.md) | Own wall velocity and pressure conditions. Begin with analytic geometry and add validated mesh conversion. |
| [R16 · Geometry](decisions/geometry-and-fields/r16-robust-mesh-geometry-and-operations.md) | Trial Geogram for offline mesh Booleans and compare difficult cases with exact CGAL operations. |
| [R17 · Collision](decisions/geometry-and-fields/r17-collision-detection-and-acceleration-structures.md) | Keep collision response in the engine. Benchmark Embree for mesh queries and test continuous motion separately. |

### Numerical infrastructure

| Assessment | Recommended scope |
| --- | --- |
| [R18 · Linear algebra](decisions/numerics/r18-vector-matrix-and-tensor-math.md) | Keep the engine's storage types and use Eigen privately for difficult decompositions and reference solutions. |
| [R19 · Iterative solvers](decisions/numerics/r19-sparse-linear-algebra-and-iterative-solvers.md) | Compare matrix-free preconditioned conjugate gradients with the existing red-black SOR on identical pressure systems. |
| [R20 · Multigrid](decisions/numerics/r20-multigrid-and-pressure-preconditioning.md) | If pressure dominates, include AMGCL in that comparison. Count hierarchy rebuilds and memory as the surface moves. |
| [R21 · Time integration](decisions/numerics/r21-time-integration-and-nonlinear-solvers.md) | Use SUNDIALS within stiff models where needed. Reserve PETSc for large problems needing its solver infrastructure. |
| [R22 · Spectral methods](decisions/numerics/r22-fourier-transforms-and-spectral-methods.md) | Use PocketFFT for an eligible CPU problem. The moving free-surface mask prevents a direct FFT projection here. |
| [R23 · Discrete operators](decisions/numerics/r23-differential-operators-and-discretisation-tools.md) | Own staggered divergence, pressure gradient and boundary contributions. Verify the same operators across solvers. |

The pressure comparison should include a completely enclosed liquid component. Enforce flux compatibility and fix its constant pressure mode before applying conjugate gradients. Compare post-projection divergence directly because each library can use a different residual norm.

### Performance and hardware

| Assessment | Recommended scope |
| --- | --- |
| [R24 · CPU execution](decisions/performance/r24-cpu-parallelism-and-task-scheduling.md) | Keep OpenMP. Profile independent work before adding a second task runtime. |
| [R25 · SIMD](decisions/performance/r25-simd-and-portable-vectorisation.md) | Use compiler vectorization and OpenMP SIMD. Trial Highway only for a measured bottleneck. |
| [R26 · GPU backend](decisions/performance/r26-gpu-programming-backend.md) | On a supported NVIDIA workstation, compare a complete device-resident CUDA step against CPU at matched error. Consider HIP for AMD. |
| [R27 · Portability](decisions/performance/r27-performance-portability-abstractions.md) | Compare Kokkos with the native path when multiple target backends justify the investment. |
| [R28 · Device data](decisions/performance/r28-memory-ownership-allocation-and-device-residency.md) | Own buffers and define borrowed-view lifetimes and synchronization. Add DLPack for a specific client. |
| [R29 · Kernel prototyping](decisions/performance/r29-kernel-generation-and-rapid-numerical-prototyping.md) | Use Warp or Taichi for isolated research when iteration speed matters. Keep the core usable without a Python runtime. |
| [R30 · Distributed execution](decisions/performance/r30-distributed-and-multi-gpu-simulation.md) | Verify two MPI ranks on the split tank after F1. Defer multi-GPU work. |

A GPU test must include irregular particle scatter, projection, the cost of snapshots at the intended frequency, and any required readback. Keep a CPU path for checking conservation and deterministic ordering. No GPU speedup is assumed.

### Physical models

| Assessment | Recommended scope |
| --- | --- |
| [R31 · PIC, FLIP and APIC](decisions/physics/r31-pic-flip-and-apic-liquid-transfers.md) | Keep FLIP and PIC. Trial APIC for rotating motion with boundary and reseeding checks. |
| [R32 · Smoke and fire](decisions/physics/r32-eulerian-gases-smoke-and-combustion.md) | Build a gas participant on the shared grid. Include clear air in projection and label stylized fire assumptions. |
| [R33 · SPH](decisions/physics/r33-smoothed-particle-hydrodynamics.md) | Use an isolated SPlisHSPlasH comparison if meshless shots justify a second liquid method. |
| [R34 · Lattice Boltzmann](decisions/physics/r34-lattice-boltzmann-methods.md) | Defer until a concrete workload benefits after accounting for the number of steps per simulated second. |
| [R35 · Material point method](decisions/physics/r35-material-point-methods-for-solids-and-granular-materials.md) | Build a nodal MLS-MPM participant for bulk sand or large deformation when those shots are scheduled. |
| [R36 · Rigid bodies](decisions/physics/r36-rigid-body-dynamics-and-constraints.md) | Implement one-axis motion locally. Evaluate Jolt for articulated props, stacks and frictional contact. |
| [R37 · Deformable solids](decisions/physics/r37-deformable-solids-and-finite-elements.md) | For fixed-topology elastic parts, scope a small tetrahedral model. Compare Chrono if contact becomes central. |
| [R38 · Multiphase interfaces](decisions/physics/r38-multiphase-interfaces-and-surface-tension.md) | Verify liquid–air curvature and surface tension before resolving a second fluid. |
| [R39 · Fluid–structure interaction](decisions/physics/r39-fluid-structure-interaction.md) | Own boundary velocity, pressure traction and equal-and-opposite impulse. Verify an immersed sphere after the planar piston. |
| [R40 · Thermal transport](decisions/physics/r40-thermal-transport-and-phase-changes.md) | Start with enthalpy and equal-density phase change. Track latent heat explicitly. |
| [R41 · Secondary effects](decisions/physics/r41-multiscale-transitions-and-secondary-effects.md) | Start with visual spray, foam and bubbles. Physical droplet transfer requires debiting the parent liquid's mass and momentum. |

Choose new participants by the next scene. Smoke exercises field reuse, sand exercises material history, and rigid props exercise contact. Building all three at once would make errors in the coupling layer harder to isolate.

### Persistence and production

| Assessment | Recommended scope |
| --- | --- |
| [R42 · Restart](decisions/data-and-production/r42-simulation-restart-and-binary-storage.md) | Store versioned, accepted checkpoints in serial HDF5. Test interrupted publication before optimizing throughput. |
| [R43 · Scientific data](decisions/data-and-production/r43-scientific-data-conventions-and-metadata.md) | Test openPMD with an independent reader for staggered components, units and sample times. |
| [R44 · Scenes](decisions/data-and-production/r44-scene-descriptions-and-configuration.md) | Own a versioned JSON manifest and validate both its shape and physical compatibility. |
| [R45 · Volumes](decisions/data-and-production/r45-volumetric-rendering-caches.md) | Export OpenVDB sequences for volumetric rendering. Check scale, transforms and playback time. |
| [R46 · Liquid surfaces](decisions/data-and-production/r46-liquid-surface-reconstruction-and-meshing.md) | Own particle-to-field reconstruction. Trial OpenVDB meshing on splashes, thin sheets and wall contact. |
| [R47 · Geometry caches](decisions/data-and-production/r47-geometry-and-animation-interchange.md) | Start with Alembic Ogawa for changing surfaces. Verify velocities and ID handling in the intended Blender version. |
| [R48 · Blender](decisions/data-and-production/r48-blender-integration-and-python-bindings.md) | Have a Python extension submit scenes to a headless C++ worker and import published caches. |
| [R49 · Cache reuse](decisions/data-and-production/r49-cache-dependencies-and-selective-resimulation.md) | Track dependencies and restart feedback groups together. Reuse upstream results for independent downstream edits. |

For example, changing the spray shader should reuse the entire bake. Changing a one-way spray emission rule should reuse liquid history if the cached inputs are sufficient. Changing the mass of a two-way coupled prop requires replaying both liquid and prop from a compatible checkpoint before the change.

### Verification and software engineering

| Assessment | Recommended scope |
| --- | --- |
| [R50 · Numerical verification](decisions/verification-and-engineering/r50-numerical-verification-and-benchmark-methodology.md) | Own the headless reference cases, conservation checks and refinement tests. Use experimental comparisons for physical validation. |
| [R51 · Scientific inspection](decisions/verification-and-engineering/r51-scientific-inspection-with-paraview-vtk-and-xdmf.md) | Export optional VTK XML for ParaView and preserve native MAC face locations. |
| [R52 · Profiling](decisions/verification-and-engineering/r52-performance-profiling-and-regression-testing.md) | Own the regression harness. Use opt-in Tracy and add Google Benchmark or Nsight when the workload calls for them. |
| [R53 · Packaging](decisions/verification-and-engineering/r53-build-system-packaging-and-dependency-management.md) | Keep CMake, pin dependencies, and test headless release archives on clean machines. |
| [R54 · Redistribution](decisions/verification-and-engineering/r54-dependency-licensing-and-commercial-redistribution.md) | Inventory the files and linked libraries each package ships. Resolve project licensing and verify the pinned dependency terms before release. |
| [R55 · Plugins](decisions/verification-and-engineering/r55-plugin-architecture-public-api-and-abi-stability.md) | Start with source-built adapters and a versioned job and cache contract. Revisit a native ABI when measurements justify it. |

The records are source-based assessments. Implementation effort is estimated, and the proposed benchmark and integration results remain to be measured.
