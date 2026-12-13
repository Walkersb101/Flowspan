# Coupling independent fluid simulations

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

## F2. Let each simulation choose its timestep

Repeat F1 with A taking one step and B taking two per exchange window,
then swap roles. Each solver chooses local steps up to the common end time.
Specify when boundary samples are valid and how crossings reach the neighbour
during substeps. Compare integrated fluxes and impulses over the same interval.
Do not equate a final velocity sample with a window average.

Start from the existing [window helper](../include/sync/time_window.hpp).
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
consistency. Follow [AGENTS.md](../AGENTS.md) for builds and sanitizers.
Record matched commands, hardware, solver settings, accuracy, median runtime
and spread per simulated second. Include exchange, iteration and retry costs.

Fluid–solid coupling remains a later track. Preserve the [piston and replay
results](COUPLING_VERIFICATION.md). Different liquid materials and surface
tension are separate physical extensions.

## F1 verification record before the MPI refactor

Working tree based on 3622aa2d490b16dbf71c0c9e2d16de247e4b24fc, Intel Core
Ultra 7 255H, portable headless Release, deterministic seeding. Follow the
[benchmark commands](../README.md#split-tank-wave-benchmark) three times with
four OpenMP threads and once with one. Each case runs 288 steps at 1/240 s.
The driver alternates split and reference execution order each step.

| Launch | Markers | Split seconds per simulated second, median (range) | Unsplit, median (range) | Peak surface difference | Mean pressure exchanges per step |
|---|---:|---:|---:|---:|---:|
| Rest | 65,536 | 1.064 (1.034–1.166) | 0.375 (0.373–0.411) | 0 | 144 |
| Left | 66,560 | 1.120 (1.094–1.130) | 0.396 (0.370–0.399) | 0.00623 | 150.72 |
| Right | 66,560 | 1.113 (1.108–1.169) | 0.387 (0.382–0.414) | 0.00688 | 150.53 |

The final one- and four-thread CSV traces matched byte for byte. Maximum
normal velocity mismatch was 3.13e-6 and maximum split divergence was
9.23e-5 per second, rounded up. All 32 tests passed in headless Debug,
Release and ASan/UBSan builds. The wave driver checks counts and side
membership. Individual marker identities and external wall impulses are
not independently audited. The pressure sweeps run serially in one process.
No network timings were measured.

## F1b verification on one host before communication optimization

Same base revision, machine and cases as the F1 record above, with F1b
working-tree edits. Reproduce using the [two-process commands](../README.md#two-process-split-tank).
The normal headless Debug, Release and ASan/UBSan builds each passed 33
tests. The MPI Release build passed 34 including the two-rank smoke test.

The four-thread in-process benchmark checked every marker by original ID
at every step. Both launch directions and the resting pool had zero maximum
position, velocity and probe-height differences against the unsplit run.
The two predictions of wet interface velocity matched exactly before copying
the owner's value. Peak divergence was 9.98e-5 per second rounded up.
The integrated face flux and marker transport estimates still differed by
up to 0.001641 cubic units. Matching trajectories tests partition invariance,
not exact conservation of the underlying particle method.

Both local MPI and TCP loopback with one thread per rank passed all three
288-step comparisons against the in-process solver. Each rank verified
particle arrays, IDs and diagnostics at every step. Stable ordering and
matching red-black pressure updates remove the previous partition-dependent
arithmetic. This requires matching grids, steps, arithmetic and solve order.

For timing, alternate the two launch commands three times with
`left 288` and omit `--verify`. The 66,560-marker case took a median
1.087 s (1.065–1.170) with default MPI and 1.536 s (1.524–1.599) over
loopback. In the second pair, rank 0 spent 0.175 and 0.612 s respectively
inside MPI Sendrecv, including data transfer and waiting. Peak RSS for
ranks 0 and 1 was 27,552 and 27,672 KiB with default MPI and 24,828 and
24,564 KiB over loopback. Ranks sent 137,066,316 and 131,118,252 payload
bytes respectively, plus 2,306,144 transport header bytes each. The
64,304 pressure exchanges per rank count individual colour updates.

**Outstanding** — repeat verification and timings on two physical hosts.
Only one host was available. Loopback cannot establish cross-host performance.

## F1b communication optimization

On the same Intel Core Ultra 7 255H, compare the preceding F1b working
tree with the optimized build based on 3622aa2d490b16dbf71c0c9e2d16de247e4b24fc.
Use the portable headless Release configuration with MPI enabled. Save the
old executable before rebuilding. Run each command for both executables
in four rounds, reversing executable order each round. Use the deterministic
66,560-marker left launch at dt = 1/240 s. Omit verification while timing.

```sh
OMP_NUM_THREADS=1 mpiexec -n 2 "$exe" left 288
OMP_NUM_THREADS=1 mpiexec -n 2 --mca pml ob1 --mca btl self,tcp --mca btl_tcp_if_include lo "$exe" left 288
```

| Transport | Baseline seconds, median (range) | Optimized seconds, median (range) | Median time in Sendrecv, baseline → optimized |
|---|---:|---:|---:|
| Local MPI | 1.267 (1.133–1.617) | 1.149 (0.961–1.309) | 0.207 → 0.190 s |
| TCP loopback | 1.812 (1.642–2.264) | 1.209 (1.131–1.439) | 0.777 → 0.321 s |

Use the slower rank's accumulated Sendrecv time per run. This includes
waiting for the other rank. The local timing ranges overlap. Both transports
used one physical machine.

Per rank, pressure exchanges fell from 64,304 to 32,440. Recomputing the
neighbour's red seam cells requires one source exchange per active step.
Sending the two black layers then takes one exchange per sweep. Bounded
pressure, convergence and diagnostic packets include their own validation
header and skip a separate size handshake. MPI Sendrecv calls fell from
143,846 (two per exchange plus one per step) to 42,507. Total application
bytes sent across both ranks fell from 272,796,856 to 266,647,000.
The main saving is fewer synchronization points.

Run the [verification commands](../README.md#two-process-split-tank) with
`all 288 --verify` on both transports. All three cases passed on each.
The four-thread in-process benchmark produced the same CSV bytes as before
the optimization. Maximum particle position, particle velocity, wet interface
velocity and probe height differences against the unsplit reference were
zero. Debug, Release and sanitizer builds passed 34 tests each, including
the sloped surface touching the walls. The MPI build passed 35 tests.

## Wider pressure halos

The default remains one sweep per exchange. Eight pressure columns gave
the lowest median TCP loopback time here. Sixteen minimized call count
but duplicated enough work to slow both transports. Measure the actual
cluster before selecting a width. The replicated region only covers pressure.
For the widest setting it spans the entire neighbouring half of this tank.

Each batch performs two colour updates per sweep. Each update consumes
one column of valid neighbour data. The sender can omit red pressures in
the first column because the receiver already computed them exactly, and
in the last column because only black neighbours are needed there.
The relaxation factor, residual checks and stopping threshold are unchanged.

| Pressure columns | Sweeps | Pressure exchanges | Sendrecv calls | Sent MB | Local MPI seconds | TCP loopback seconds | TCP Sendrecv seconds |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 (previous binary) | 1 | 32,440 | 42,507 | 266.6 | 1.024 (1.010–1.030) | 1.255 (1.227–1.300) | 0.346 |
| 4 | 2 | 16,652 | 26,719 | 303.1 | 1.080 (1.023–1.125) | 1.259 (1.226–1.335) | 0.323 |
| 8 | 4 | 8,614 | 18,681 | 324.4 | 1.122 (1.070–1.153) | 1.210 (1.166–1.233) | 0.234 |
| 16 | 8 | 4,595 | 14,662 | 341.8 | 1.302 (1.245–1.347) | 1.375 (1.366–1.386) | 0.239 |

Counts are per rank over 288 steps, including setup packets. Sent MB sums
both ranks' application payloads and transport headers. Times are medians
with ranges in parentheses. Sendrecv uses the slower rank per run.
The baseline executable had SHA-256
`fc30d87d0856e7666521c889defe25bcbc0f016818c88add8ffffc6e26685cd0`.
Use the same hardware, base revision, deterministic scene and timing commands
as the previous section. Build using the [batch option](../README.md#split-tank-wave-benchmark).
Run the two transports in each round, rotating sweep counts in this order
to balance run position. The orders were (1,2,4,8), (2,8,1,4), (4,1,8,2), (8,4,2,1).

For all widths, both waves and the resting pool reproduced the previous
CSV byte for byte and passed the per-marker and seam checks. Both MPI ranks
matched the in-process calculation over all 288 steps. An uneven surface
touching both end walls exercises the full width of the dependency region.
Mixed-width ranks rejected the run before stepping.

The 16-column sanitizer build passed 35 non-MPI tests. Open MPI's default
memory patcher crashed even in a standalone sanitized MPI smoke test.
For the three four-step MPI sanitizer checks, use
`ASAN_OPTIONS=detect_leaks=0 UBSAN_OPTIONS=halt_on_error=1 OMP_NUM_THREADS=1 mpiexec -n 2 --mca memory '^patcher' "$exe" all 4 --verify`.
Leak detection remained enabled for the non-MPI suite.
