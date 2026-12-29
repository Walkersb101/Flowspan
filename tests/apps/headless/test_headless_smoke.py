#!/usr/bin/env python3
"""Smoke test for flip_headless CLI + telemetry JSONL and Blender scripts."""
import json
import py_compile
import subprocess
import sys
import tempfile
from pathlib import Path


def main() -> int:
    if len(sys.argv) != 4:
        print(
            "Usage: test_headless_smoke.py <flip_headless_bin> <repo_root> <telemetry_enabled>",
            file=sys.stderr,
        )
        return 2

    headless_bin = Path(sys.argv[1])
    repo_root = Path(sys.argv[2])
    telemetry_flag = sys.argv[3].strip().upper()
    if telemetry_flag in ("ON", "TRUE", "1", "YES"):
        telemetry_enabled = True
    elif telemetry_flag in ("OFF", "FALSE", "0", "NO"):
        telemetry_enabled = False
    else:
        print(f"Invalid telemetry_enabled flag: {sys.argv[3]!r}", file=sys.stderr)
        return 2

    for bad_frames in ("junk", "1junk", "0"):
        bad = subprocess.run(
            [str(headless_bin), "--frames", bad_frames, "--log-level", "warn"],
            capture_output=True,
            text=True,
        )
        assert bad.returncode == 2, (
            f"Expected exit 2 for --frames {bad_frames!r}, got {bad.returncode} "
            f"(stderr={bad.stderr!r})"
        )

    with tempfile.TemporaryDirectory(prefix="flowspan_headless_smoke_") as tmpdir:
        telemetry_path = Path(tmpdir) / "telemetry.jsonl"
        if telemetry_enabled:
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

            bad_telemetry_path = Path(tmpdir) / "nonexistent_dir" / "telemetry.jsonl"
            bad_tel = subprocess.run(
                [
                    str(headless_bin),
                    "--frames", "1",
                    "--telemetry", str(bad_telemetry_path),
                    "--log-level", "warn",
                ],
                capture_output=True,
                text=True,
            )
            assert bad_tel.returncode == 2, (
                f"Expected exit 2 for invalid telemetry path, got {bad_tel.returncode} "
                f"(stderr={bad_tel.stderr!r})"
            )
        else:
            result = subprocess.run(
                [str(headless_bin), "--frames", "2", "--log-level", "warn"],
                capture_output=True,
                text=True,
                check=True,
            )
            assert "particles," in result.stdout, f"Unexpected stdout: {result.stdout!r}"

            disabled_tel = subprocess.run(
                [
                    str(headless_bin),
                    "--frames", "1",
                    "--telemetry", str(telemetry_path),
                    "--log-level", "warn",
                ],
                capture_output=True,
                text=True,
            )
            assert disabled_tel.returncode == 2, (
                f"Expected exit 2 for --telemetry with telemetry OFF, got {disabled_tel.returncode} "
                f"(stderr={disabled_tel.stderr!r})"
            )
            assert not telemetry_path.exists(), (
                "Telemetry file should not be created when telemetry is OFF"
            )

    # Verify Blender Python add-on and scene builder stay syntactically valid.
    for rel in (
        "blender/flowspan_addon/__init__.py",
        "blender/flowspan_addon/materials.py",
        "blender/build_waterfall_scene.py",
    ):
        script = repo_root / rel
        assert script.is_file(), f"Missing Blender script: {script}"
        py_compile.compile(str(script), doraise=True)

    return 0


if __name__ == "__main__":
    sys.exit(main())
