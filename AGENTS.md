# FlipFluid engineering rules

## 1. Keep the code close to the math

Mathematical clarity and simplicity come first. Write the solver so a reader
can trace each implementation step back to the equation or numerical method.
Use names that identify physical quantities and numerical stages. Document units,
grid locations, sign conventions, and boundary conditions where they matter.

Prefer significantly more readable code that the compiler can optimize. Use
straightforward loops and data layouts. Inspect compiler reports and benchmark
real workloads when performance matters. Hand-optimize a loop only when profiling
identifies it as a bottleneck and measurements show a meaningful benefit that
justifies the extra complexity. Document any assumptions the optimization relies on.

## 2. Make structure a deliberate decision

Give each module and function a clear responsibility. Choose boundaries, data
ownership, and dependencies based on how the solver works and how the code is
likely to change. Review these choices when adding a feature. Introduce an
abstraction when it clarifies the math, the responsibilities, or the data flow.

Agents have ownership of the codebase and permission to restructure it when
the project's scope changes and the existing structure stops serving it.
Explain the reason for a consequential structural change and verify the
behavior that callers rely on.

## 3. Use the appropriate model for the work

Use Sol for the main implementation work. Use the lowest-capability available
model that can reliably complete the testing task. Match the model to the
verification required, including numerical checks and benchmark interpretation
when those are part of the task.

## 4. Benchmark realistic simulations and guard accuracy

Benchmark representative simulations over enough timesteps to capture their
behavior as they evolve. Use isolated kernel benchmarks to diagnose costs and
full simulation runs to validate timestep improvements.

Compare like for like. Match the starting conditions, particle count, grid
resolution, timestep, solver settings and accuracy targets, step count, build
flags, hardware, and thread configuration. When practical, alternate
baseline and candidate runs in the same session and report the median and
spread. Record the setup and disclose any differences that affect comparison.

Use representative benchmark cases to check for both runtime and numerical
regressions. Define suitable tolerances for the case, such as post-projection
divergence or error against a reference solution. Check boundary behavior and
thread consistency where they matter. Report performance and accuracy together
so a change in solver behavior is visible alongside any speedup.

Record the revision, exact command, and any random seed needed to reproduce a
benchmark. Keep a regression case for each workload that matters to the project.
Use a controlled runner for hard timing thresholds and account for run-to-run
variation when setting them.

## 5. Make invariants and parallel ownership explicit

Use standard C++ containers and RAII for owning resources. Validate inputs at
entry points and use assertions for internal assumptions such as valid MAC-grid
indices. Record what each solver stage reads, writes, and invalidates. When a
stage reuses cached data, document when that data must be rebuilt.

Keep shared writes to a minimum. For a parallel loop, make it clear which
worker owns each output and where a barrier or reduction is required. For
example, assume that two particles can contribute to the same grid face.
Preserve deterministic accumulation where the solver relies on it. If the
order changes, measure the resulting error and check it across thread counts.

## 6. Give numerical changes an independent check

Test a small case with a known answer when changing a numerical method. For
example, check a transfer against hand-computed face weights or check pressure
projection against prescribed boundary conditions and a divergence tolerance.
Keep a focused regression test for a reproduced bug. Use the headless presets
to verify solver changes through the timestep and include the sanitizer preset
when changing indexing, storage, or memory ownership.

Keep portable builds working. Use the native Release build for local SIMD
measurements and verify generated instructions when a speedup depends on
vectorization. Treat changes to floating-point precision, compiler math flags,
and convergence criteria as numerical changes and validate them accordingly.

## References

- [C++ Core Guidelines](https://isocpp.github.io/CppCoreGuidelines/CppCoreGuidelines)
- [Best Practices for Scientific Computing](https://doi.org/10.1371/journal.pbio.1001745)
- [Good Enough Practices in Scientific Computing](https://doi.org/10.1371/journal.pcbi.1005510)
