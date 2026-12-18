# Flowspan engineering rules

## 1. Keep the code close to the math

Mathematical clarity and simplicity come first. Write the solver so a reader
can trace each implementation step back to the equation or numerical method.
Use names that identify physical quantities and numerical stages. Define
physical, geometric, and solver-tuning thresholds as named `constexpr`
constants with clear context rather than scattering magic numbers in code. Keep
roadmap milestone labels (such as F1 or F2) in planning documents, never in
source filenames, symbols, error messages, or test tags. Document units, grid
locations, sign conventions, and boundary conditions where they matter.

Prefer significantly more readable code that the compiler can optimize. Use
straightforward loops and data layouts. Inspect compiler reports and benchmark
real workloads when performance matters. Hand-optimize a loop only when profiling
identifies it as a bottleneck and measurements show a meaningful benefit that
justifies the extra complexity. Document any assumptions the optimization relies on.

## 2. Treat modularity and reuse as design priorities

Plan for a large codebase. Before adding code, identify its owner, callers,
dependencies, and the existing implementation that can be reused. Keep shared
math in one place when its units, assumptions and numerical order agree.
Extract a reusable component when responsibilities diverge or callers need
the same behavior. Avoid speculative interfaces and duplicated solver logic.

Do not build general capabilities as isolated one-task islands. When adding or
changing a general world-space, physical, or synchronization feature (such as
gravity, time synchronization, stability diagnostics, scene configuration, or
viewer controls), wire it into all applicable solvers, modes, and callers so
every path benefits from the same contract — never hardcode a one-off copy in a
single scene or leave existing modes silently ignoring the new control.

Keep dependencies pointing inward. Geometry and numerical primitives stay
independent of solvers. Synchronization owns time, protocol and acceptance.
FLIP owns fluid equations, marker ownership and boundary data. MPI transports
messages without knowing the fluid model. Applications assemble components
and own presentation, command-line parsing and benchmark reporting.

Keep public contracts small in `include/<component>`, implementation details
in `src/<component>`, executable entry points in `apps`, and matching tests in
`tests/<component>`. Register files in the component's CMake target. Keep
optional dependencies optional. Update the README component map when a
boundary changes. Check that a reusable component can build and be tested
independently of its optional callers.

Give each application its own directory under `apps/`, with its entry point,
private helpers and CMake file. Keep related entry points together when they
run the same workload through different transports. Put their tests in the
matching directory under `tests/apps/`. Name private files so their owner and
purpose are easy to find. Keep the README a short map of where to work and put
detailed workflows in `docs/guides/`. Document implemented numerical methods
in `docs/methods/`, plans and investigations in `docs/research/`, and measured
results in `docs/verification/`. Use descriptive filenames and update the
documentation index when adding or moving a page.

Own the codebase. Restructure components whenever the current layout obscures
responsibilities or makes the code hard to find, read, test or extend. Remove
obsolete code once you have checked its callers and confirmed it serves no
supported behavior. Git history already records removed code. Explain
consequential structural changes and verify the behavior callers rely on.

Keep generated outputs under one ignored top-level directory, `build/`.
Use a subdirectory per CMake configuration or benchmark variant. Remove stale
generated build trees when replacing them.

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

### Complete milestones only after controlling numerical error

Investigate unexpected numerical errors as they emerge. Reproduce the
behavior on a focused case and record the hypothesis, matched reference,
and measured error before changing the method. Fix regressions at their
source and add a check that would catch a recurrence. Judge error against
a stated tolerance and check the trend under refinement when convergence
is an acceptance criterion. When the reference is numerical, check
that its uncertainty is smaller than the error change being judged.

A numerical milestone is complete only when its material errors are
understood and controlled on the relevant cases. A solver can finish a
run and still fail its numerical acceptance criteria. Keep the milestone
open when an error is unexplained, exceeds its tolerance, or worsens under
refinement without a supported explanation. Record the evidence and the
remaining investigation before advancing the roadmap.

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

Every new solver or coupling method must include:
1. A **physical energy or speed bound** (e.g. total mechanical energy `KE + PE`
   and `max_speed`) checked over enough steps to expose exponential blow-up.
2. A **hydrostatic rest** check across the interface or overlap.
Never rely on finiteness and divergence alone to validate numerical stability.

Keep portable builds working. Use the native Release build for local SIMD
measurements and verify generated instructions when a speedup depends on
vectorization. Treat changes to floating-point precision, compiler math flags,
and convergence criteria as numerical changes and validate them accordingly.

## 7. Use Google C++ formatting

The root `.clang-format` is authoritative. Use the pinned clang-format 19.1.7
through `uv run tools/format.py` before committing C++ changes. Verify with
`uv run tools/format.py --check`. Configure editors to use the repository
style. Do not reformat generated or third-party code. Keep broad formatting
changes separate from functional changes for review.

## 8. Test behavior and use coverage to identify gaps

Run `uv run tools/coverage.py` for line and branch coverage of project C++,
including MPI and the viewer. Use uncovered code to guide tests for relevant
behavior and failure modes. Coverage is diagnostic and has no numeric gate.
Never remove checks or relax tolerances to raise a coverage score.

Test each component in isolation and its contracts in integration. For a
defect, reproduce the failing behavior with a regression test before closing
the fix. When extending or specializing an existing simulation or coupling path
(such as adding nested refinement, rotated domains, or multi-rank transport),
review the existing regression tests for the base path and mirror or extend
them for the new path — never assume base-path tests cover the new branch.
Cover invalid inputs, exceptions, partial exchanges, rejected steps,
replay, concurrency and boundaries where relevant. Assert observable outcomes
with an independent expected result. Give tests involving peers timeouts.
Exercise real transports alongside controlled fault injection.

Coverage complements the numerical, sanitizer and benchmark requirements above.
If an environment prevents a check, identify the blocker, affected code and
remaining verification. Never claim full coverage from a partial build.

## References

- [C++ Core Guidelines](https://isocpp.github.io/CppCoreGuidelines/CppCoreGuidelines)
- [Best Practices for Scientific Computing](https://doi.org/10.1371/journal.pbio.1001745)
- [Good Enough Practices in Scientific Computing](https://doi.org/10.1371/journal.pcbi.1005510)
