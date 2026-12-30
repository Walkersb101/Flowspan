# /// script
# requires-python = ">=3.9"
# dependencies = ["gcovr==8.9"]
# ///
"""Run the full C++ coverage suite with GCC, MPI and the viewer enabled."""
import os
from pathlib import Path
import subprocess

root = Path(__file__).resolve().parents[1]
os.chdir(root)
out = Path("build/coverage")
fast = out / "commands"
jobs = int(os.environ.get("CMAKE_BUILD_PARALLEL_LEVEL", "4"))
omp_threads = 2 if jobs >= 4 else 1
test_jobs = max(1, jobs // omp_threads)


def run(*args):
    subprocess.run(
        args, check=True, env={**os.environ, "OMP_NUM_THREADS": str(omp_threads)}
    )


# Instrument libraries, applications and tests in Debug. For the long CLI
# simulations collect application coverage with optimized, uninstrumented
# kernels. The same kernels are instrumented in the Debug suite above.
run("cmake", "--preset", "debug", "-B", out, "-DFLIP_BUILD_MPI=ON",
    "-DFLIP_COVERAGE=ON", "-DBUILD_TESTING=ON",
    f"-DFLIP_TEST_OMP_THREADS={omp_threads}")
run("cmake", "--build", out, "-j", str(jobs))
run("cmake", "--preset", "headless-release", "-B", fast, "-DBUILD_TESTING=OFF",
    "-DFLIP_COVERAGE=OFF", "-DFLIP_CLI_COVERAGE=ON")
run("cmake", "--build", fast, "-j", str(jobs), "--target", "flip_headless", "flip_wave")
for counters in out.rglob("*.gcda"):
    counters.unlink()
run("ctest", "--test-dir", out, "-j", str(test_jobs), "--output-on-failure", "--no-tests=error")
run(fast / "flip_headless")
run(fast / "flip_wave", out / "wave.csv", "all")
gcov_exe = os.environ.get("GCOV", "gcov")
# High-frequency D3Q19 direction loops legitimately exceed gcovr's default
# suspicious-hit heuristic across 200+ tests; disable only that threshold so
# legitimate execution counts are preserved while keeping strict parse errors.
run("gcovr", "--gcov-executable", gcov_exe, "-f", "^src/", "-f", "^include/",
    "-f", "^apps/", "--merge-lines", "--exclude-noncode-lines",
    "--gcov-suspicious-hits-threshold=0",
    "--txt", "-", "--print-summary", "--html-details", out / "index.html",
    "--json-summary", out / "summary.json", out)
