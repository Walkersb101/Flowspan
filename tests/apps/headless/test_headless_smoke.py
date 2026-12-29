#!/usr/bin/env python3
"""Smoke test for flip_headless CLI + telemetry JSONL and Blender scripts."""
import json
import py_compile
import subprocess
import sys
import tempfile
from pathlib import Path


def main() -> int:
    if len(sys.argv) != 3:
        print("Usage: test_headless_smoke.py <flip_headless_bin> <repo_root>", file=sys.stderr)
        return 2

    headless_bin = Path(sys.argv[1])
    repo_root = Path(sys.argv[2])

    with tempfile.TemporaryDirectory(prefix="flowspan_headless_smoke_") as tmpdir:
        telemetry_path = Path(tmpdir) / "telemetry.jsonl"
        result = subprocess.run(
            [
                str(headless_bin),
                "--frames", "4",
                "--telemetry", str(telemetry_path),
                "--log-level", "warn",
            ],
            capture_output=True,
            text=True,
            check=True,
        )
        assert "particles," in result.stdout, f"Unexpected stdout: {result.stdout!r}"
        assert telemetry_path.is_file(), "Telemetry JSONL file was not created"
        lines = [line for line in telemetry_path.read_text().splitlines() if line.strip()]
        assert len(lines) == 4, f"Expected 4 telemetry frames, got {len(lines)}"
        for idx, line in enumerate(lines):
            rec = json.loads(line)
            assert rec["event"] == "headless_frame", rec
            assert rec["fields"]["frame"] == idx, rec
            assert rec["fields"]["particles"] > 0, rec
            assert rec["fields"]["frame_ms"] >= 0.0, rec

    # Verify Blender Python add-on and scene builder stay syntactically valid.
    for rel in (
        "blender/flowspan_addon/__init__.py",
        "blender/build_waterfall_scene.py",
    ):
        script = repo_root / rel
        assert script.is_file(), f"Missing Blender script: {script}"
        py_compile.compile(str(script), doraise=True)

    return 0


if __name__ == "__main__":
    sys.exit(main())
