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
jobs = os.environ.get("CMAKE_BUILD_PARALLEL_LEVEL", "4")


def run(*args):
    subprocess.run(args, check=True, env={**os.environ, "OMP_NUM_THREADS": "1"})


# Instrument libraries, applications and tests in Debug. For the long CLI
# simulations collect application coverage with optimized, uninstrumented
# kernels. The same kernels are instrumented in the Debug suite above.
run("cmake", "--preset", "debug", "-B", out, "-DFLIP_BUILD_MPI=ON",
    "-DFLIP_COVERAGE=ON", "-DFLIP_PRESSURE_BATCH=4", "-DBUILD_TESTING=ON")
run("cmake", "--build", out, "-j", jobs)
run("cmake", "--preset", "headless-release", "-B", fast, "-DBUILD_TESTING=OFF",
    "-DFLIP_PRESSURE_BATCH=4", "-DFLIP_COVERAGE=OFF", "-DFLIP_CLI_COVERAGE=ON")
run("cmake", "--build", fast, "-j", jobs, "--target", "flip_headless", "flip_wave")
for counters in out.rglob("*.gcda"):
    counters.unlink()
run("ctest", "--test-dir", out, "-j", jobs, "--output-on-failure")
run(fast / "flip_headless")
run(fast / "flip_wave", out / "wave.csv", "all")
run("gcovr", "-f", "^src/", "-f", "^include/", "-f", "^apps/",
    "--merge-lines", "--exclude-noncode-lines", "--txt", "-", "--print-summary",
    "--html-details", out / "index.html", "--json-summary", out / "summary.json",
    "--fail-under-line", "100", out)
