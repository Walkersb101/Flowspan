"""Regression checks for the packet acceptance reader."""

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SURVEY = Path(__file__).resolve().parents[3] / "tools" / "coupling_survey.py"


class PacketAcceptanceTest(unittest.TestCase):
    def setUp(self):
        self.rows = [
            {
                "case": "reference",
                "time_s": time,
                "probe_x_m": x,
                "dx_m": 0.5,
                "dt_s": 18,
                "elevation_m": 0,
                "discharge_m2s": 0,
                "energy_per_density": 0,
                "initial_wave_energy_per_density": 1.0,
                "initial_crest_volume_height_m": 0.0,
                "rest_speed_ms": 0,
                "peak_speed_ms": 0,
                "bounds_pass": 1,
            }
            for time in (0, 18, 36)
            for x in (8, 10)
        ]

    def read_packet(self, rows):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "packet.csv"
            with path.open("w", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=rows[0])
                writer.writeheader()
                writer.writerows(rows)
            return subprocess.run(
                [sys.executable, str(SURVEY), "--packet", str(path),
                 "--require-packet-bounds"],
                capture_output=True, text=True, check=False,
            )

    def test_complete_packet_passes(self):
        self.assertEqual(self.read_packet(self.rows).returncode, 0)

    def test_complete_packet_reports_a_physical_bound_failure(self):
        for row in self.rows:
            if row["time_s"] == 36:
                row["bounds_pass"] = 0
        self.assertEqual(self.read_packet(self.rows).returncode, 1)

    def test_missing_tail_cannot_hide_a_failure(self):
        rows = [row for row in self.rows if (row["time_s"], row["probe_x_m"]) != (36, 8)]
        rows[-1]["bounds_pass"] = 0
        result = self.read_packet(rows)
        self.assertEqual(result.returncode, 2)
        self.assertIn("each packet probe", result.stderr)

    def test_conflicting_probe_flags_are_rejected(self):
        self.rows[-1]["bounds_pass"] = 0
        result = self.read_packet(self.rows)
        self.assertEqual(result.returncode, 2)
        self.assertIn("conflicting reference bound flags", result.stderr)

    def test_spoofed_bounds_pass_with_excessive_speed_is_rejected(self):
        for row in self.rows:
            if row["time_s"] == 36:
                row["peak_speed_ms"] = 9.0
                row["bounds_pass"] = 1
        result = self.read_packet(self.rows)
        self.assertEqual(result.returncode, 1)
        self.assertIn("reference", result.stderr)

    def test_spoofed_bounds_pass_with_excessive_energy_ratio_is_rejected(self):
        for row in self.rows:
            row["initial_wave_energy_per_density"] = 1.0
            row["initial_crest_volume_height_m"] = 0.0
            if row["time_s"] == 36:
                row["energy_per_density"] = 4.5
                row["bounds_pass"] = 1
        result = self.read_packet(self.rows)
        self.assertEqual(result.returncode, 1)
        self.assertIn("reference", result.stderr)

    def test_default_all_reference_pair_is_accepted(self):
        extended = [dict(row, case="extended_reference") for row in self.rows]
        result = self.read_packet(self.rows + extended)
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_rest_case_with_zero_wave_energy_scale_is_accepted(self):
        rest = [
            dict(
                row,
                case="rest",
                initial_wave_energy_per_density=0.0,
                initial_crest_volume_height_m=0.0,
            )
            for row in self.rows
        ]
        result = self.read_packet(rest)
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_secondary_probe_excessive_speed_is_rejected(self):
        for row in self.rows:
            if row["time_s"] == 36 and row["probe_x_m"] == 10:
                row["peak_speed_ms"] = 9.0
                row["bounds_pass"] = 1
        result = self.read_packet(self.rows)
        self.assertEqual(result.returncode, 1)
        self.assertIn("reference", result.stderr)

    def test_non_rest_zero_energy_scale_with_jump_is_rejected(self):
        for row in self.rows:
            row["initial_wave_energy_per_density"] = 0.0
            if row["time_s"] == 36:
                row["energy_per_density"] = 99.0
                row["bounds_pass"] = 1
        result = self.read_packet(self.rows)
        self.assertEqual(result.returncode, 1)
        self.assertIn("reference", result.stderr)


if __name__ == "__main__":
    unittest.main()
