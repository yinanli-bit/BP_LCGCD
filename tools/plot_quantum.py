#!/usr/bin/env python3
"""Plot Fig. 3/4-style quantum LER and the existing BP/postprocessing metrics."""
import argparse
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# Edit this array; [] draws all experiments in CSV order.
plot_cases = []


def binomial_cdf(k, n, p):
    """Sum from the largest term, avoiding underflow in the binomial tails."""
    mode = min(k, int((n + 1) * p))
    log_mass = (math.lgamma(n + 1) - math.lgamma(mode + 1) - math.lgamma(n - mode + 1)
                + mode * math.log(p) + (n - mode) * math.log1p(-p))
    total = term = 1.0
    for j in range(mode, 0, -1):
        term *= j / (n - j + 1) * (1 - p) / p
        total += term
    term = 1.0
    for j in range(mode, k):
        term *= (n - j) / (j + 1) * p / (1 - p)
        total += term
    return math.exp(log_mass) * total


def binomial_interval(failures, frames):
    """Exact 95% Clopper-Pearson; zero failures use a one-sided upper limit."""
    if failures == 0:
        return 0.0, -math.expm1(math.log(.05) / frames)

    def endpoint(k, probability):
        low, high = 0.0, 1.0
        for _ in range(60):
            mid = (low + high) / 2
            if binomial_cdf(k, frames, mid) > probability:
                low = mid
            else:
                high = mid
        return (low + high) / 2

    lower = endpoint(failures - 1, .975)
    upper = 1.0 if failures == frames else endpoint(failures, .025)
    return lower, upper


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path, nargs="+")
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--cases", nargs="+", default=plot_cases)
    parser.add_argument("--labels", nargs="+", help="one code label per CSV, e.g. d=5 d=7 d=9")
    args = parser.parse_args()
    if args.labels and len(args.labels) != len(args.csv):
        parser.error("--labels requires one label per CSV")
    groups = []
    rows = []
    for index, path in enumerate(args.csv):
        with path.open(newline="") as stream:
            points = list(csv.DictReader(line for line in stream if not line.startswith("#")))
        label = args.labels[index] if args.labels else path.parent.name if len(args.csv) > 1 else ""
        groups.append((label, points))
        rows.extend(points)
    if not rows or any(float(row["p"]) <= 0 for row in rows):
        parser.error("CSV must contain simulation rows with positive p")
    available = list(dict.fromkeys(row["experiment"] for row in rows))
    cases = args.cases or available
    if set(cases) - set(available):
        parser.error(f"Unknown experiments: {', '.join(sorted(set(cases) - set(available)))}")
    output = args.output_dir or args.csv[0].parent / "plots"
    output.mkdir(parents=True, exist_ok=True)
    candidate_field = "avg_post_candidates" if "avg_post_candidates" in rows[0] else "avg_lc_searches"
    metrics = [("ler", "Logical error rate", "ler.png"),
               (candidate_field, "Average postprocessing candidates per frame",
                "post_candidates.png" if candidate_field == "avg_post_candidates" else "lc_searches.png"),
               ("avg_bp_iterations", "Average BP iterations per frame", "bp_iterations.png")]
    if "post_invocations" in rows[0] and "avg_post_seconds" in rows[0]:
        for row in rows:
            row["post_rate"] = int(row["post_invocations"]) / int(row["frames"])
            row["post_microseconds"] = 1e6 * float(row["avg_post_seconds"])
        metrics += [("post_rate", "Postprocessing invocation probability", "post_invocations.png"),
                    ("post_microseconds", "Average postprocessing CPU time per invocation (us)", "post_time.png")]
    names = {"qnms": "NMS (5/8)", "bp_osd": "BP-OSD", "bp_lcgcd": r"BP-LCGCD ($L=1$)",
             "bp_lcgcd_alpha": r"BP-LCGCD+$\alpha$ ($L=16$)"}
    colors = {"qnms": "olive", "bp_osd": "#d55e00",
              "bp_lcgcd": "forestgreen", "bp_lcgcd_alpha": "royalblue"}
    styles = {"d=5": ":", "d=7": "--", "d=9": "-"}
    for field, ylabel, filename in metrics:
        fig, ax = plt.subplots(figsize=(7, 5))
        zero_seen = False
        lower_bounds = [1e-7]
        for label, group in groups:
            for experiment in cases:
                points = sorted((row for row in group if row["experiment"] == experiment),
                                key=lambda row: float(row["p"]))
                if not points:
                    continue
                title = names.get(experiment, experiment) + (f", {label}" if label else "")
                style = dict(label=title, color=colors.get(experiment), linestyle=styles.get(label, "-"),
                             marker="o", markersize=4, linewidth=1)
                if field == "ler":
                    positive = [row for row in points if int(row["failures"]) > 0]
                    intervals = [binomial_interval(int(row["failures"]), int(row["frames"])) for row in positive]
                    lower_bounds.extend(lo for lo, _ in intervals)
                    x = [float(row["p"]) for row in positive]
                    y = [float(row["ler"]) for row in positive]
                    curve = ax.errorbar(x, y, yerr=[[v - lo for v, (lo, _) in zip(y, intervals)],
                                                  [hi - v for v, (_, hi) in zip(y, intervals)]], capsize=2, **style)
                    zero = [row for row in points if int(row["failures"]) == 0]
                    if zero:
                        zero_seen = True
                        upper = [binomial_interval(0, int(row["frames"]))[1] for row in zero]
                        lower_bounds.extend(upper)
                        ax.scatter([float(row["p"]) for row in zero], upper, marker="v", s=28,
                                   facecolors="none", edgecolors=curve.lines[0].get_color())
                else:
                    ax.plot([float(row["p"]) for row in points], [float(row[field]) for row in points], **style)
        ax.set(xlabel="Physical error rate p", ylabel=ylabel)
        ax.set_xscale("log", base=10)
        if field == "ler":
            ax.set_yscale("log", base=10)
            ax.set_xlim(min(.001, min(float(row["p"]) for row in rows)),
                        max(10**-.5, max(float(row["p"]) for row in rows)))
            ax.set_ylim(min(lower_bounds), 1)
            if zero_seen:
                handles, labels = ax.get_legend_handles_labels()
                handles.append(Line2D([], [], color="black", marker="v", markerfacecolor="none", linestyle="none"))
                ax.legend(handles, labels + ["0 failures: one-sided 95% upper limit"], fontsize=8)
            else:
                ax.legend(fontsize=8)
            fig.text(.5, .015, "Bars: exact 95% binomial confidence intervals", ha="center", fontsize=8)
            fig.tight_layout(rect=(0, .04, 1, 1))
        else:
            ax.set_ylim(bottom=0)
            ax.legend(fontsize=8)
            fig.tight_layout()
        ax.grid(which="both", alpha=.25, linewidth=.5)
        path = output / filename
        fig.savefig(path, dpi=180)
        plt.close(fig)
        print(path)


if __name__ == "__main__":
    main()
