# Solver internals

## Solver stages

[Simulation::step](../../src/flip/simulation.cpp) coordinates the timestep.
[Transfer](../../src/flip/transfer.cpp) contains both directions of particle-grid
exchange. [Extrapolation](../../src/flip/extrapolation.cpp) builds and applies
velocity stencils. [Projection](../../src/flip/projection.cpp) enforces box walls
and solves for free-surface pressure.

Each call to `Simulation::step(dt)` performs these stages.

1. Classify cells and accumulate weighted particle velocities on staggered faces.
2. Set wall-normal velocities to zero, extrapolate into air, and save the face velocities.
3. Apply gravity to interior vertical faces touching fluid.
4. Solve for pressure and subtract its gradient to reduce fluid divergence.
5. Extrapolate again and blend the sampled grid velocity (PIC) with the particle's
   old velocity plus the sampled grid change (FLIP).
6. Advect particles and handle collisions with the box.

Each step rebuilds the cell markers, face velocities, and transfer weights from
the particles at the start of the step. Occupied cells are fluid and all other
cells are air. Trilinear weights are clamped at the domain edges. Each face
stores the weighted mean of its contributing particle velocities, or zero if
it has no contributors. The unit cube includes its boundary points, and the
transfer rejects out-of-domain positions and non-finite velocities.

Pressure uses unit density, zero air pressure, and impermeable box walls.
Each step groups fluid cells by checkerboard color and records their six
neighbors. Red-black successive over-relaxation updates only those cells,
with a barrier between colors. The relaxation factor is 1.75 for grids up
to a quarter full and 1.9 for denser grids. Every eight sweeps the solver checks whether maximum
residual is below 1e-4 or 1e-5 times its initial value. It stops after at most
256 sweeps. The displayed divergence shows the remaining error.

## Data layout and parallel kernels

Particles use separate `std::vector<float>` arrays: `x/y/z` and `vx/vy/vz`.
Keep all six lengths equal using `Particles::resize`. The viewer reads the arrays
after a step completes; rendering stays on the main thread. Do not resize or
modify the arrays concurrently with a kernel or renderer. Check finite positions
and velocities at your own import boundaries if you add external data.

The MAC grid has 32 cells per axis and spacing `h = 1/32`; change
`MacGrid::resolution` to choose another size. `Field3D` stores x fastest:
`index(i,j,k) = (k * ny + j) * nx + i`. Access through `field(i,j,k)` or the
contiguous `field.values` vector. Accessors assert bounds in Debug builds; kernel
indexing must be valid in Release builds.

| Field | Dimensions | Sample position |
| --- | --- | --- |
| `u` | `(n+1, n, n)` | `(i, j+0.5, k+0.5) * h` |
| `v` | `(n, n+1, n)` | `(i+0.5, j, k+0.5) * h` |
| `w` | `(n, n, n+1)` | `(i+0.5, j+0.5, k) * h` |
| `pressure`, `divergence` | `(n, n, n)` | `(i+0.5, j+0.5, k+0.5) * h` |

The optional `parallel_for_each` helper uses
`std::ranges::for_each` over each thread's contiguous element range. An example for independent particles is

```cpp
#include "flip/parallel.hpp"

flip::parallel_for_each(particles.vy, [dt](float& velocity) {
    velocity -= 9.81f * dt;
});
```

The helper returns after all workers finish. Each element is visited once, including
when the count is not divisible by the number of threads. Do not share mutable
state between iterations. Particle components are joined with `std::views::zip`, so kernels operate on
position and velocity references directly. Grid traversal uses
`for (auto [i, j, k] : field.cells())`, which yields coordinates in x-fastest
storage order. Fills and checks use range algorithms; repeated timesteps use
`std::views::repeat`. Numeric `iota` ranges are used only to construct coordinate
axes and reference grids. The zip and Cartesian views require a C++23 standard
library; [GCC 13 added these](https://gcc.gnu.org/gcc-13/changes.html).

The grid-to-particle transfer blends current and previous face values once
per component, then samples the result using fixed-base indexed loads.
OpenMP SIMD loops cover input validation, transfer coordinates, normalization,
face blending, and particle sampling. Particle-to-grid transfer computes
coordinates in batches of 64 before accumulating the eight face contributions.
The particle scatter keeps shared face updates ordered. To check your local
build use GCC's `-fopt-info-vec-optimized` and inspect packed arithmetic in
`objdump -dC`. Native Release builds enable the host CPU's instruction set.

`OMP_NUM_THREADS` controls workers; try 1, 4, and 8 to measure overhead.
The default OpenMP limit can be excessive for this small demo. For explicit
pinning, try `OMP_PROC_BIND=close OMP_PLACES=cores`.

Particle-to-grid transfer runs up to four OpenMP sections. One section owns the cell markers
and one owns each of the three face-velocity components and its weights. Each
section visits particles in the same order at every thread count. Velocity
sums and weights are accumulated together for adjacent faces. Small particle
sets run serially to avoid starting a team. During a timestep the cell-marker
section also builds extrapolation masks while the other sections scatter.
The masks identify neighbors in fluid for each destination face in air.
Projection changes the velocities while preserving cell classifications, so
the second pass reuses those masks with the updated values.

The viewer starts with a fixed `1/120` second step, adjustable in ImGui, and limits catch-up work to eight
steps per frame. Under load it discards excess wall time to keep controls usable.
Add a CFL-based substep rule when your FLIP velocities require one. The headless
runner advances an exact number of steps. The demo renderer draws small crosses;
replace it with a particle buffer renderer if drawing becomes your bottleneck.

References: [raylib](https://github.com/raysan5/raylib),
[Dear ImGui](https://github.com/ocornut/imgui),
[rlImGui integration](https://github.com/raylib-extras/rlImGui),
[Catch2 CMake integration](https://github.com/catchorg/Catch2/blob/devel/docs/cmake-integration.md),
[OpenMP parallel SIMD loops](https://www.openmp.org/spec-html/5.0/openmpsu67.html),
[GCC OpenMP](https://gcc.gnu.org/onlinedocs/gcc/OpenMP.html).

## Deposited-mass projection

The independent wave reference projects in the metric defined by deposited
face mass. The particle-to-grid transfer sums the interpolation weights
$w_f$ on each face and divides the face momentum by $w_f$. The projection
uses the same weights. For a wet cell, let $q$ be the pressure multiplier
scaled for the stencil. Solve

$$
\sum_{f \in \partial c} \frac{q_{\mathrm{neighbor}(f)}-q_c}{w_f}
= (\nabla_h\!\cdot u^*)_c .
$$

A wall supplies no term, and an air neighbour has zero multiplier. A face
with zero deposited weight has unit mass for the projection and receives
no contribution from particle sampling. The correction to a positive
oriented interior face is $-h(q_+-q_-)/w_f$. This is the same coefficient
used in the cell equation. Diagonally preconditioned conjugate gradients
reduce the divergence residual in double precision. A fully wet box has
a zero-mean pressure gauge, and failure to meet the residual tolerance
reports an error. The stored pressure is $q h^2/(\Delta t\,\bar w)$, where
$\bar w$ is the deposited mass per wet cell in units of marker mass.

Grid-to-particle transfer samples the same positions used for deposition.
Every sampled face with positive interpolation weight therefore has
deposited support. The reference omits extrapolation during this transfer
so a stencil cannot overwrite a participating face. The positions then
advance ballistically as in the other unsplit step.

The independent wave control and both F2 domains call the same pressure
operator. The F2 call supplies the owned cell bounds and a prescribed
normal velocity at the seam. F1 still uses the uniform metric in both
solvers for its exact-match comparison. See
[multirate FLIP](multirate-flip.md) for the seam equations and
[reference resolution](../verification/reference-resolution.md) for the
reference verification.
