#!/usr/bin/env python3
"""Canonical local verification wrapper using the same presets as CI."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def run(cmd, *, cwd=ROOT, env=None):
    print(f"+ {' '.join(str(c) for c in cmd)}", flush=True)
    subprocess.run(cmd, cwd=cwd, env=env, check=True)


def git_revision():
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, text=True
        ).strip()
    except Exception:
        return "unknown"


def run_preset(preset: str, jobs: str, extra_cmake: list[str] | None = None):
    configure = ["cmake", "--preset", preset]
    if extra_cmake:
        configure.extend(extra_cmake)
    run(configure)
    run(["cmake", "--build", "--preset", preset, "-j", jobs])
    run(["ctest", "--preset", preset, "-j", jobs, "--no-tests=error"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sanitizers", action="store_true",
        help="Run the ASan + UBSan preset build and CTest suite."
    )
    parser.add_argument(
        "--integration", action="store_true",
        help="Run the Release MPI + viewer integration preset."
    )
    parser.add_argument(
        "--coverage", action="store_true",
        help="Run the instrumented coverage suite via tools/coverage.py."
    )
    parser.add_argument(
        "--full", action="store_true",
        help="Run format check, headless-debug, headless-release, sanitizers, and integration."
    )
    parser.add_argument(
        "--skip-format", action="store_true",
        help="Skip clang-format --check."
    )
    parser.add_argument(
        "-j", "--jobs", default=os.environ.get("CMAKE_BUILD_PARALLEL_LEVEL", "4"),
        help="Parallel build and test jobs (default: 4)."
    )
    args = parser.parse_args()

    print(f"Flowspan check @ {git_revision()} (jobs={args.jobs})", flush=True)

    run_default = not (args.sanitizers or args.integration or args.coverage or args.full)

    if not args.skip_format:
        run(["uv", "run", "tools/format.py", "--check"])

    if args.full:
        for preset in ("headless-debug", "headless-release", "sanitizers", "integration"):
            run_preset(preset, args.jobs)
    else:
        if run_default:
            run_preset("headless-release", args.jobs)
        if args.sanitizers:
            run_preset("sanitizers", args.jobs)
        if args.integration:
            run_preset("integration", args.jobs)

    if args.coverage:
        cov_env = {**os.environ, "CMAKE_BUILD_PARALLEL_LEVEL": str(args.jobs)}
        run(["uv", "run", "tools/coverage.py"], env=cov_env)

    print("All requested checks passed.", flush=True)


if __name__ == "__main__":
    try:
        main()
    except subprocess.CalledProcessError as exc:
        sys.exit(exc.returncode)
