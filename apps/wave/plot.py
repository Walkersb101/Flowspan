#!/usr/bin/env python3
"""Plot the two surface probe traces for each case recorded by flip_wave."""

import argparse
import csv
from collections import defaultdict

import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv_path")
    parser.add_argument("output_path")
    args = parser.parse_args()

    traces = defaultdict(lambda: defaultdict(list))
    with open(args.csv_path, newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            traces[row["case"]][float(row["probe_x"])].append(
                tuple(float(row[key]) for key in ("time", "split_height", "unsplit_height"))
            )
    if not traces:
        parser.error("the CSV contains no probe samples")

    figure, axes = plt.subplots(
        len(traces), 2, sharex=True, sharey=True, squeeze=False,
        figsize=(9, 2.65 * len(traces)), layout="constrained",
    )
    for row_axes, (case, probes) in zip(axes, traces.items()):
        for axis, (probe, trace) in zip(row_axes, sorted(probes.items())):
            time, split, unsplit = zip(*trace)
            axis.plot(time, unsplit, label="Unsplit")
            axis.plot(time, split, "--", label="Split")
            axis.set_title(f"{case.capitalize()} initial state · x = {probe:g}")
            axis.grid(alpha=0.25)
        row_axes[0].set_ylabel("Water height")
    axes[0, 0].legend()
    figure.supxlabel("Time (s)")
    figure.savefig(args.output_path, dpi=160)


if __name__ == "__main__":
    main()
