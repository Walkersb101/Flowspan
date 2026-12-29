#!/usr/bin/env python3
"""Summarize numerical coupling evidence from ocean and packet CSV runs."""

import argparse
import csv
import json
import math
from pathlib import Path
from statistics import fmean

# Seconds from packet initialization. The early window ends before the
# earliest short-wall return from the initial packet support at shallow c.
INCIDENT = (0.5, 7.5)
SEAM = (7.5, 15.0)
WALL = (16.0, 33.0)
ARRIVAL_FRACTION = 0.05
PACKET_DURATION_S = 36.0
PACKET_STEP_TOLERANCE = 1e-7
PACKET_SPEED_LIMIT_MS = 0.6
PACKET_ENERGY_RATIO_LIMIT = 4.0
PACKET_REFERENCE_PAIR = ("reference", "extended_reference")
REST_CASES = ("rest",)
PACKET_CASES = ("short_inlet", "long_inlet", "reference", "extended_reference")
SHELF_CASES = ("short_shelf", "long_shelf")
COMPARISONS = (
    "seam_return", "early_downstream_influence", "late_downstream_return",
    "shelf_seam_return", "early_shelf_downstream_influence", "late_shelf_downstream_return",
    "seam_reference_uncertainty", "wall_reference_uncertainty",
)


def rows(path):
    with Path(path).open(newline="") as source:
        reader = csv.DictReader(source)
        if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError(f"{path} has an empty or ambiguous CSV header")
        data = list(reader)
        if any(None in row or None in row.values() for row in data):
            raise ValueError(f"{path} has an incomplete CSV record")
        return data


def column(data, name):
    if not data or name not in data[0]:
        raise ValueError(f"missing diagnostic {name}")
    values = [float(row[name]) for row in data]
    if not all(math.isfinite(value) for value in values):
        raise ValueError(f"nonfinite diagnostic {name}")
    return values


def rms(values):
    return math.sqrt(fmean(value * value for value in values))


def ocean_summary(path):
    data = rows(path)
    result = {
        "frames": len(data),
        "peak_height_rms_m": max(column(data, "inlet_height_rms_m")),
        "height_rms_over_run_m": rms(column(data, "inlet_height_rms_m")),
        "peak_normal_speed_rms_ms": max(column(data, "inlet_normal_velocity_rms_ms")),
        "max_inventory_residual_m3": max(map(abs, column(data, "volume_error_m3"))),
        "net_requested_volume_m3": column(data, "cumulative_target_m3")[-1],
        "net_shelf_discharge_m3": column(data, "coastal_outlet_m3")[-1],
        "peak_water_speed_ms": max(column(data, "max_water_speed_ms")),
    }
    if "inlet_mac_volume_m3" in data[0]:
        mac = column(data, "inlet_mac_volume_m3")
        target = column(data, "cumulative_target_m3")
        per_frame_target = [target[0]] + [b - a for a, b in zip(target, target[1:])]
        shelf_work = column(data, "shelf_outlet_pressure_work_j")
        flip_work = column(data, "inlet_cell_pressure_work_j")
        result.update(
            net_mac_volume_m3=sum(mac),
            max_frame_mac_target_difference_m3=max(
                abs(a - b) for a, b in zip(mac, per_frame_target)
            ),
            dry_adjacent_inflow_m3=sum(column(data, "inlet_unsupported_inflow_m3")),
            dry_adjacent_outflow_m3=sum(column(data, "inlet_unsupported_outflow_m3")),
            shelf_pressure_work_j=sum(shelf_work),
            flip_cell_pressure_work_j=sum(flip_work),
            signed_work_estimate_difference_j=sum(a - b for a, b in zip(shelf_work, flip_work)),
            absolute_work_estimate_difference_j=sum(abs(a - b) for a, b in zip(shelf_work, flip_work)),
        )
    return result


def packet_summary(path):
    data = rows(path)
    names = {row["case"] for row in data}
    reference_pair = names == set(PACKET_REFERENCE_PAIR)
    standalone = len(names) == 1 and names <= set(PACKET_CASES + SHELF_CASES + REST_CASES)
    if not standalone and not reference_pair and (
        not set(PACKET_CASES) <= names
        or names.intersection(SHELF_CASES) not in (set(), set(SHELF_CASES))
    ):
        raise ValueError("packet study is missing a control or a shelf pair")
    cases = {case: {} for case in sorted(names)}
    times = column(data, "time_s")
    probes = column(data, "probe_x_m")
    heights = column(data, "elevation_m")
    discharges = column(data, "discharge_m2s")
    timesteps = column(data, "dt_s")
    dt = timesteps[0]
    if dt <= 0 or any(step != dt for step in timesteps):
        raise ValueError("packet sample timesteps must be positive and agree")
    step_count = PACKET_DURATION_S / dt
    if not math.isfinite(step_count):
        raise ValueError("packet timestep is too small for the run duration")
    final_step = round(step_count)
    if final_step < 1 or not math.isclose(final_step * dt, PACKET_DURATION_S):
        raise ValueError("packet timestep must divide the run duration")
    flags = column(data, "bounds_pass") if "bounds_pass" in data[0] else [None] * len(data)
    if any(flag not in (0, 1, None) for flag in flags):
        raise ValueError("packet has a nonbinary bounds_pass value")
    steps = {}
    case_flags = {}
    for row, t, x, height, discharge, flag in zip(
        data, times, probes, heights, discharges, flags
    ):
        if not 0 <= t <= PACKET_DURATION_S:
            raise ValueError(f"packet time {t} is outside the run")
        tick = round(t / dt)
        if not 0 <= tick <= final_step or abs(t / dt - tick) > PACKET_STEP_TOLERANCE:
            raise ValueError(f"packet time {t} is off the timestep grid")
        sample_ticks = steps.setdefault((row["case"], x), set())
        if tick in sample_ticks:
            raise ValueError(f"duplicate {row['case']} sample at {t=} {x=}")
        sample_ticks.add(tick)
        prior = case_flags.setdefault((row["case"], tick), flag)
        if prior != flag:
            raise ValueError(f"conflicting {row['case']} bound flags at {t=}")
        key = (t, x)
        cases[row["case"]][key] = (height, discharge)
    reference = next(iter(cases.values()))
    if not reference or any(samples.keys() != reference.keys() for samples in cases.values()):
        raise ValueError("packet cases must have identical synchronized probe grids")
    if any(len(ticks) != final_step + 1 for ticks in steps.values()):
        raise ValueError("each packet probe must cover every step of the full 36 s run")
    bounds = {}
    first_probe = min(probes)
    for case in cases:
        # Energy, speed and work apply to the full tank, repeated at each probe.
        # Validate every probe row so a failure on a secondary probe cannot hide.
        case_rows = [row for row in data if row["case"] == case]
        subset = sorted(
            (row for row in case_rows if float(row["probe_x_m"]) == first_probe),
            key=lambda row: float(row["time_s"]),
        )
        rows_by_time = {}
        for row in case_rows:
            rows_by_time.setdefault(float(row["time_s"]), []).append(row)

        energy = column(subset, "energy_per_density")
        speeds = column(subset, "peak_speed_ms")
        all_speeds = column(case_rows, "peak_speed_ms")
        all_energies = column(case_rows, "energy_per_density")
        flags = column(subset, "bounds_pass") if "bounds_pass" in subset[0] else []
        has_scale = "initial_wave_energy_per_density" in subset[0]
        scale = (
            column(subset, "initial_wave_energy_per_density")[0]
            if has_scale
            else None
        )
        step_passes = []
        for idx, row0 in enumerate(subset):
            t_val = float(row0["time_s"])
            probe_rows = rows_by_time[t_val]
            csv_ok = (flags[idx] == 1) if flags else True
            row_ok = csv_ok
            for prow in probe_rows:
                pspeed = float(prow["peak_speed_ms"])
                penergy = float(prow["energy_per_density"])
                if not (math.isfinite(pspeed) and pspeed <= PACKET_SPEED_LIMIT_MS):
                    row_ok = False
                if not math.isfinite(penergy):
                    row_ok = False
                if case == "rest":
                    if has_scale:
                        pscale = float(prow["initial_wave_energy_per_density"])
                        if not (math.isfinite(pscale) and pscale >= 0.0):
                            row_ok = False
                else:
                    if not has_scale:
                        row_ok = False
                    else:
                        pscale = float(prow["initial_wave_energy_per_density"])
                        if not (math.isfinite(pscale) and pscale > 0.0):
                            row_ok = False
                        else:
                            ratio = abs(penergy - energy[0]) / pscale
                            if not (math.isfinite(ratio) and ratio <= PACKET_ENERGY_RATIO_LIMIT):
                                row_ok = False
            step_passes.append(row_ok)
        bounds[case] = {
            "rest_speed_ms": max(column(case_rows, "rest_speed_ms")),
            "peak_water_speed_ms": max(all_speeds),
            "min_mechanical_energy_per_density": min(all_energies),
            "max_abs_mechanical_energy_change_per_density": max(
                abs(value - energy[0]) for value in all_energies
            ),
            "bounds_pass": all(step_passes) if flags else (False if not all(step_passes) else None),
        }
        if flags or not all(step_passes):
            bounds[case]["first_bound_failure_s"] = next(
                (float(row["time_s"]) for row, ok in zip(subset, step_passes) if not ok),
                None,
            )
        if scale is not None:
            if scale > 0.0:
                bounds[case]["peak_energy_change_over_initial_wave_energy"] = (
                    bounds[case]["max_abs_mechanical_energy_change_per_density"] / scale
                )
            bounds[case]["initial_crest_volume_height_m"] = column(subset, "initial_crest_volume_height_m")[0]
        if "column_volume_m3" in subset[0]:
            volumes = column(subset, "column_volume_m3")
            if volumes[0] > 0:
                bounds[case]["initial_column_volume_m3"] = volumes[0]
                bounds[case]["max_column_volume_drift_m3"] = max(
                    abs(value - volumes[0]) for value in volumes
                )
                potential = column(subset, "column_wave_potential_per_density")
                bounds[case]["peak_column_wave_potential_per_density"] = max(potential)
        if case in SHELF_CASES:
            bounds[case]["shelf_pressure_work_j"] = sum(column(subset, "shelf_outlet_pressure_work_j"))
            bounds[case]["flip_cell_pressure_work_j"] = sum(column(subset, "inlet_cell_pressure_work_j"))

    if standalone or reference_pair:
        return {
            "dx_m": column(data, "dx_m")[0],
            "dt_s": column(data, "dt_s")[0],
            "case_bounds": bounds,
        }

    reference = cases["reference"]
    incident = [state for (t, _), state in reference.items() if INCIDENT[0] <= t < INCIDENT[1]]
    # Estimate the carrier admittance from the travel of the incident pulse
    # in the monolithic numerical reference. The sign is for a left-going wave.
    celerity = -sum(h * q for h, q in incident) / sum(h * h for h, _ in incident)
    if not math.isfinite(celerity) or celerity <= 0:
        raise ValueError("reference has no resolvable left-going incident packet")

    def characteristic(height, discharge, direction):
        return 0.5 * (height + direction * discharge / celerity)

    incoming = [characteristic(h, q, -1) for h, q in incident]
    incident_peak = max(map(abs, incoming))
    incident_rms = rms(incoming)

    incident_q = [q for _, q in incident]
    incident_q_peak = max(map(abs, incident_q))
    incident_q_rms = rms(incident_q)

    def difference(first, second, window, direction):
        a, b = cases[first], cases[second]
        residuals = [
            (characteristic(a[key][0] - b[key][0], a[key][1] - b[key][1], direction), key)
            for key in a if window[0] <= key[0] <= window[1]
        ]
        peak, (time, x) = max(residuals, key=lambda sample: abs(sample[0]))
        discharge = [(a[key][1] - b[key][1], key) for _, key in residuals]
        q_peak, (q_time, q_x) = max(discharge, key=lambda sample: abs(sample[0]))
        arrival_s = {}
        for q, (t, x) in sorted(discharge, key=lambda sample: sample[1]):
            if abs(q) >= ARRIVAL_FRACTION * incident_q_peak:
                arrival_s.setdefault(str(x), t)
        return {
            "discharge_arrival_threshold_over_incident": ARRIVAL_FRACTION,
            "discharge_arrival_s_by_probe_m": arrival_s,
            "discharge_peak_over_incident": abs(q_peak) / incident_q_peak,
            "discharge_rms_over_incident": rms([q for q, _ in discharge]) / incident_q_rms,
            "discharge_peak_time_s": q_time,
            "discharge_peak_probe_x_m": q_x,
            "peak_over_incident": abs(peak) / incident_peak,
            "rms_over_incident": rms([value for value, _ in residuals]) / incident_rms,
            "peak_time_s": time,
            "peak_probe_x_m": x,
        }

    result = {
        "dx_m": column(data, "dx_m")[0],
        "dt_s": column(data, "dt_s")[0],
        "incident_window_s": INCIDENT,
        "seam_window_s": SEAM,
        "wall_window_s": WALL,
        "incident_peak_m": incident_peak,
        "incident_rms_m": incident_rms,
        "reference_admittance_ms": celerity,
        "seam_return": difference("long_inlet", "reference", SEAM, 1),
        "early_downstream_influence": difference("short_inlet", "long_inlet", SEAM, 1),
        "late_downstream_return": difference("short_inlet", "long_inlet", WALL, -1),
        "seam_reference_uncertainty": difference("reference", "extended_reference", SEAM, 1),
        "wall_reference_uncertainty": difference("reference", "extended_reference", WALL, -1),
        "case_bounds": bounds,
    }
    if set(SHELF_CASES) <= names:
        result["shelf_seam_return"] = difference("long_shelf", "reference", SEAM, 1)
        result["early_shelf_downstream_influence"] = difference("short_shelf", "long_shelf", SEAM, 1)
        result["late_shelf_downstream_return"] = difference("short_shelf", "long_shelf", WALL, -1)
    return result


def markdown(oceans, packets):
    print("# Coupling survey")
    for name, metrics in oceans.items():
        print(f"\n## Ocean run — {name}\n")
        for key, value in metrics.items():
            print(f"- `{key}` {value:.6g}")
        if "flip_cell_pressure_work_j" not in metrics:
            print("- Pressure-work and MAC discharge evidence missing from this CSV.")
    for name, metrics in packets.items():
        print(f"\n## Packet study — {name}\n")
        if "seam_return" in metrics:
            print("Ratios use synchronized depth-integrated discharge differences. "
                  "Height-based characteristics are exploratory and included in JSON.\n")
            print("| Comparison | Discharge peak / incident | Discharge RMS / incident | Peak time (s) | Probe x (m) |")
            print("| --- | ---: | ---: | ---: | ---: |")
            for key in COMPARISONS:
                if key not in metrics:
                    continue
                row = metrics[key]
                print(f"| {key.replace('_', ' ')} | {row['discharge_peak_over_incident']:.3%} | "
                      f"{row['discharge_rms_over_incident']:.3%} | {row['discharge_peak_time_s']:g} | "
                      f"{row['discharge_peak_probe_x_m']:g} |")
        print("| Case | Peak speed (m/s) | Peak energy change / initial wave energy | First bound failure (s) |")
        print("| --- | ---: | ---: | ---: |")
        for case, bounds in metrics["case_bounds"].items():
            ratio = bounds.get("peak_energy_change_over_initial_wave_energy")
            failure = bounds.get("first_bound_failure_s")
            ratio_text = f"{ratio:.3f}" if ratio is not None else "Unavailable"
            failure_text = f"{failure:g}" if failure is not None else (
                "Pass" if bounds["bounds_pass"] else "Unavailable"
            )
            print(f"| {case} | {bounds['peak_water_speed_ms']:.3f} | {ratio_text} | {failure_text} |")
        failed = [case for case, bounds in metrics["case_bounds"].items() if bounds["bounds_pass"] is False]
        if failed:
            print("\nPhysical bounds failed for " + ", ".join(failed) + ".")
    print("\n## Open evidence\n")
    for issue, status in OPEN_EVIDENCE.items():
        print(f"- **{issue}** {status}")


OPEN_EVIDENCE = {
    "Water transfer": "Track actual signed marker crossings, unmet per-face flux, and tangential momentum.",
    "Free surface": "Separate reconstruction error, subcell phase bias and the live height response.",
    "Ocean exterior": "Provide a reciprocal outgoing-wave response at the prescribed spectral boundary.",
    "Pressure traction": "The hydrostatic shelf estimate and FLIP adjacent-cell estimate do not close a reciprocal work budget.",
    "Wave transmission": "Measure incoming transmission, phase, and refinement. Check reference uncertainty and physical bounds before using return ratios.",
    "Synchronization": "Compare synchronized substeps, impulse and work under time refinement.",
    "Air and spray": "Measure topology-change momentum, reentry energy and SPH fallback usage.",
    "Solid boundaries": "Run moving-wave and cut-cell refinement checks over sloped and thin obstacles.",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ocean", type=Path, action="append", default=[], metavar="CSV")
    parser.add_argument("--packet", type=Path, action="append", default=[], metavar="CSV")
    parser.add_argument("--json", action="store_true", help="Emit machine-readable results")
    parser.add_argument(
        "--require-packet-bounds",
        action="store_true",
        help="Exit unsuccessfully if any packet case fails or lacks a physical bound result",
    )
    args = parser.parse_args()
    if args.require_packet_bounds and not args.packet:
        parser.error("--require-packet-bounds requires at least one --packet")
    try:
        oceans = {str(path): ocean_summary(path) for path in args.ocean}
        packets = {str(path): packet_summary(path) for path in args.packet}
        if args.json:
            print(json.dumps({"ocean": oceans, "packet": packets, "open": OPEN_EVIDENCE}, indent=2))
        else:
            markdown(oceans, packets)
        if args.require_packet_bounds:
            failures = [
                f"{path} ({case})"
                for path, packet in packets.items()
                for case, bounds in packet["case_bounds"].items()
                if bounds["bounds_pass"] is not True
            ]
            if failures:
                parser.exit(1, "Packet bounds failed or unavailable for " + ", ".join(failures) + "\n")
    except (OSError, ValueError, KeyError, ZeroDivisionError) as error:
        parser.exit(2, f"coupling survey: {error}\n")


if __name__ == "__main__":
    main()
