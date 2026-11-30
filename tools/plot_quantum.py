#!/usr/bin/env python3
"""Plot quantum LER, BP work, and postprocessing work/time for selected experiments."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Edit this array; [] draws all experiments in CSV order.
plot_cases = []
# Current baseline: plot_cases = ["qnms", "bp_osd", "bp_lcgcd"]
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
    rows = list(csv.DictReader(line for line in stream if not line.startswith("#")))
if not rows:
    parser.error("CSV has no simulation rows")
available = list(dict.fromkeys(row["experiment"] for row in rows))
cases = args.cases or available
unknown = set(cases) - set(available)
if unknown:
    parser.error(f"Unknown experiments: {', '.join(sorted(unknown))}")
output = args.output_dir or args.csv.parent / "plots"
output.mkdir(parents=True, exist_ok=True)

candidate_field = "avg_post_candidates" if "avg_post_candidates" in rows[0] else "avg_lc_searches"
metrics = [
    ("ler", "Logical error rate", "ler.png"),
    (candidate_field, "Average postprocessing candidates per frame",
     "post_candidates.png" if candidate_field == "avg_post_candidates" else "lc_searches.png"),
    ("avg_bp_iterations", "Average BP iterations per frame", "bp_iterations.png"),
]
if "post_invocations" in rows[0] and "avg_post_seconds" in rows[0]:
    for row in rows:
        row["post_rate"] = int(row["post_invocations"]) / int(row["frames"])
        row["post_microseconds"] = 1e6 * float(row["avg_post_seconds"])
    metrics += [
        ("post_rate", "Postprocessing invocation probability", "post_invocations.png"),
        ("post_microseconds", "Average postprocessing CPU time per invocation (us)", "post_time.png"),
    ]

for field, ylabel, filename in metrics:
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
