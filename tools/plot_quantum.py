#!/usr/bin/env python3
"""Plot three curves per selected experiment from the quantum simulation CSV."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Edit this array; [] draws all experiments in CSV order.
plot_cases = []
# Same algorithm, different BP rounds:
# plot_cases = [f"lc_T{t}" for t in [1, 2, 4, 8]]
# Same algorithm, different delta (use matching names in main.c):
# plot_cases = [f"lc_d{delta}" for delta in [2, 4, 6]]

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("csv", type=Path)
parser.add_argument("--output-dir", type=Path)
parser.add_argument("--cases", nargs="+", default=plot_cases,
                    help="optional override of plot_cases, in legend order")
args = parser.parse_args()
with args.csv.open(newline="") as stream:
    rows = list(csv.DictReader(stream))
if not rows:
    parser.error("CSV has no simulation rows")
available = list(dict.fromkeys(row["experiment"] for row in rows))
cases = args.cases or available
unknown = set(cases) - set(available)
if unknown:
    parser.error(f"Unknown experiments: {', '.join(sorted(unknown))}")
output = args.output_dir or args.csv.parent / "plots"
output.mkdir(parents=True, exist_ok=True)

for field, ylabel, filename in (
    ("ler", "Logical error rate", "ler.png"),
    ("avg_lc_searches", "Average LC-GCD candidates per frame", "lc_searches.png"),
    ("avg_bp_iterations", "Average BP iterations per frame", "bp_iterations.png"),
):
    fig, ax = plt.subplots()
    for experiment in cases:
        points = sorted((row for row in rows if row["experiment"] == experiment), key=lambda row: float(row["p"]))
        ax.plot([float(row["p"]) for row in points], [float(row[field]) for row in points], "o-", label=experiment)
    ax.set(xlabel="Physical Pauli error rate p", ylabel=ylabel)
    ax.set_ylim(bottom=0)
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    path = output / filename
    fig.savefig(path)
    plt.close(fig)
    print(path)
