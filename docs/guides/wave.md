# Split-tank benchmarks

## Split-tank wave benchmark

```sh
cmake --preset headless-release
cmake --build --preset headless-release -j 6
OMP_NUM_THREADS=4 ./build/headless-release/flip_wave build/wave.csv all
MPLBACKEND=Agg uv run --no-project --with matplotlib apps/wave/plot.py build/wave.csv build/wave.png
```

Use `rest`, `left` or `right` instead of `all` to select one case. Each run
compares a split tank with the same particles in an unsplit tank over 288
steps. The plot shows surface heights at x = 0.375 and 0.625. The executable
returns a failure status if a numerical check fails.

Two FLIP instances own 16 × 32 × 32 cells each. The left domain owns the
shared normal velocity at x = 0.5. A particle on that plane belongs to the
right domain. Two columns of neighbouring data support particle transfer
and velocity interpolation. Stable particle IDs preserve deposition order
when particles move between domains.

The pressure solve runs diagonally preconditioned conjugate gradients in the
deposited-mass metric across both halves. Each CG iteration exchanges the seam
search-direction column in `Stage::pressure` and two global scalar reductions
in `Stage::convergence` (using deterministic left-then-right addition so MPI
matches the in-process split solver bit-for-bit), followed by one final seam
exchange of the converged pressure before applying the velocity correction.

The right domain predicts wet interface velocities before accepting the
left domain's values. The benchmark requires zero seam velocity mismatch and
tight double-precision ULP tolerances on particle positions, velocities, and
probe heights against the unsplit reference. See the
[cluster milestone](../research/coupling-roadmap.md#f1b-run-the-same-tank-in-two-processes).

## Two-process split tank

Enable MPI in a separate build. The default presets keep the solver and
viewer independent of MPI. Use an MPI installation with a C++ compiler
wrapper and launcher from the same distribution.

```sh
cmake --preset headless-release -B build/mpi -DFLIP_BUILD_MPI=ON
cmake --build build/mpi -j 6
ctest --test-dir build/mpi --output-on-failure
OMP_NUM_THREADS=1 mpiexec -n 2 ./build/mpi/flip_mpi_wave all 288 --verify
OMP_NUM_THREADS=1 mpiexec -n 2 ./build/mpi/flip_mpi_wave left 288
```

Use verification to compare the two processes with the in-process split
solver. Use the ordinary `flip_wave` executable to compare that solver
with a single, unsplit tank. Run without verification for performance and
memory measurements so the reference simulation does not affect them.

For two machines, install the same executable and compatible MPI runtime
on each host. The packed messages use native byte order, floating-point
representation and record layout. Use compatible machines and builds.
With Open MPI and a shared working directory, replace
`node-a,node-b` with the allocated hosts and run from the project root.

```sh
OMP_NUM_THREADS=1 mpiexec --host node-a,node-b --map-by ppr:1:node -n 2 \
    -x OMP_NUM_THREADS ./build/mpi/flip_mpi_wave all 288 --verify
```

For an Open MPI TCP check on a single host, use the loopback interface.

```sh
OMP_NUM_THREADS=1 mpiexec -n 2 --mca pml ob1 --mca btl self,tcp \
    --mca btl_tcp_if_include lo ./build/mpi/flip_mpi_wave all 288 --verify
```

Loopback exercises TCP serialization and transport on one machine. It
cannot measure inter-host latency or verify deployment on a cluster.

## Independent timesteps

Run the in-process multirate wave benchmark with independent local step
counts. The fifth argument divides the nominal window of 1/120 second, and an
optional sixth argument sets the interface pressure tolerance in m²/s²
(default 0.0015). A rejected window can be retried at a smaller duration. The
CSV reports the actual shared time and step counts and compares probes with a
time-refined unsplit tank. Both use the deposited-mass projection. The CSV
reports column-maximum heights and continuous marker-volume heights at the
probes.

```sh
cmake --preset headless-release
cmake --build --preset headless-release --target flip_multirate_wave
OMP_NUM_THREADS=1 ./build/headless-release/flip_multirate_wave left 2 3 12 1 > build/f2-left.csv
OMP_NUM_THREADS=1 ./build/headless-release/flip_multirate_wave right 5 3 12 1 > build/f2-right.csv
```

See [multirate FLIP](../methods/multirate-flip.md) for the current accuracy
checks and limitations.

Run the deposited-mass unsplit control separately to check sensitivity to
its own timestep. The output includes maximum speed and divergence.
The arguments after the case are the number of steps per 1/120 s probe
sample and the number of probe samples.

```sh
OMP_NUM_THREADS=1 ./build/headless-release/flip_multirate_wave --reference right 40 144 > build/f2-reference-right-40.csv
```
