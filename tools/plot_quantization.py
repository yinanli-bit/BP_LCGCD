#!/usr/bin/env python3
"""Group single-alpha BP-LCGCD curves by width tuple; select baselines explicitly."""
import argparse
import csv
from pathlib import Path
import re

from plot_quantum import plt, plot_ler, Line2D


def read_curves(inputs):
    paths = []
    for path in inputs:
        if path.is_dir():
            path /= "manifest.csv"
        if path.name == "manifest.csv":
            with path.open(newline="") as stream:
                paths.extend(path.parent / row["csv"] for row in csv.DictReader(stream))
        else:
            paths.append(path)
    curves = {}
    for path in dict.fromkeys(paths):
        lines = path.read_text().splitlines()
        metadata = {}
        for line in lines:
            if line.startswith("#"):
                metadata.update(re.findall(r"([\w]+)=([^\s]+)", line))
        rows = list(csv.DictReader(line for line in lines if not line.startswith("#")))
        for name in dict.fromkeys(row["experiment"] for row in rows):
            points = sorted((row for row in rows if row["experiment"] == name), key=lambda row: float(row["p"]))
            if any(float(row["p"]) <= 0 for row in points):
                raise ValueError(f"Nonpositive p: {path}")
            if name in curves:
                raise ValueError(f"Duplicate curve {name}; select one run for each baseline/configuration")
            mode = metadata["QUANTIZATION_MODE"]
            widths = tuple(map(int, metadata["widths"].split(";"))) if mode == "ON" else None
            curves[name] = dict(rows=points, widths=widths, step=float(metadata["resolution"]) if widths else None,
                                code=metadata.get("code", Path(metadata["hx"]).parent.name))
    return curves


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path, nargs="+", help="run directories, manifests or result CSVs")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--float-baseline", default="float", help="exact floating curve name")
    parser.add_argument("--fixed-baseline", help="exact fixed curve name; enables width-comparison mode")
    parser.add_argument("--widths", nargs="+", help="selected groups, e.g. 5,5,5,4,3,5")
    parser.add_argument("--xlim", nargs=2, type=float)
    parser.add_argument("--ylim", nargs=2, type=float)
    parser.add_argument("--pdf", action="store_true")
    args = parser.parse_args()
    curves = read_curves(args.inputs)
    baselines = [args.float_baseline] + ([args.fixed_baseline] if args.fixed_baseline else [])
    for name in baselines:
        if name not in curves:
            parser.error(f"Missing baseline: {name}")
    if curves[args.float_baseline]["widths"]:
        parser.error("--float-baseline must select an OFF curve")
    if args.fixed_baseline and not curves[args.fixed_baseline]["widths"]:
        parser.error("--fixed-baseline must select an ON curve")
    codes = {curve["code"] for curve in curves.values()}
    if len(codes) != 1:
        parser.error("Compare one code per invocation")
    code = next(iter(codes))
    groups = list(dict.fromkeys(c["widths"] for c in curves.values() if c["widths"]))
    if args.widths:
        requested = [tuple(map(int, value.split(","))) for value in args.widths]
        if set(requested) - set(groups):
            parser.error("Requested width group has no data")
        groups = requested
    palette = ["#0072b2", "#009e73", "#cc79a7", "#56b4e9", "#332288", "#882255", "#44aa99", "#999933", "#aa4499"]
    colors = {step: palette[i % len(palette)] for i, step in
              enumerate(sorted({c["step"] for c in curves.values() if c["widths"]}))}
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for widths in groups:
        fig, ax = plt.subplots(figsize=(7, 5))
        selected = [name for name, c in curves.items() if c["widths"] == widths and name not in baselines]
        selected.sort(key=lambda name: curves[name]["step"])
        zero_seen, bounds, all_p = False, [1e-7], []
        for name in baselines + selected:
            curve = curves[name]
            if name == args.float_baseline:
                style = dict(label="Float (OFF)", color="black", linestyle="--", marker="o")
            elif name == args.fixed_baseline:
                label = ",".join(map(str, curve["widths"]))
                style = dict(label=f"Fixed baseline ({label}), Δ={curve['step']:g}", color="#d55e00", linestyle="-.", marker="s")
            else:
                style = dict(label=f"Δ={curve['step']:g}", color=colors[curve["step"]], linestyle="-", marker="o")
            zero, limits = plot_ler(ax, curve["rows"], markersize=4, linewidth=1, **style)
            zero_seen |= zero; bounds.extend(limits)
            all_p.extend(float(row["p"]) for row in curve["rows"])
        ax.set(xlabel="Physical error rate p", ylabel="Logical error rate",
               title=f"{code}: BP-LCGCD, ({','.join(map(str, widths))})")
        ax.set_xscale("log", base=10); ax.set_yscale("log", base=10)
        ax.set_xlim(args.xlim or (min(all_p)*.9, max(all_p)*1.1))
        ax.set_ylim(args.ylim or (min(bounds), 1))
        handles, labels = ax.get_legend_handles_labels()
        if zero_seen:
            handles.append(Line2D([], [], color="black", marker="v", markerfacecolor="none", linestyle="none"))
            labels.append("0 failures: one-sided 95% upper limit")
        ax.legend(handles, labels, fontsize=8)
        ax.grid(which="both", alpha=.25, linewidth=.5)
        fig.text(.5, .015, "Bars: exact 95% binomial confidence intervals", ha="center", fontsize=8)
        fig.tight_layout(rect=(0, .04, 1, 1))
        mode = "widths" if args.fixed_baseline else "resolution"
        stem = args.output_dir / f"{code}_{'_'.join(map(str, widths))}_{mode}"
        for suffix in (["png", "pdf"] if args.pdf else ["png"]):
            path = stem.with_suffix("." + suffix)
            if path.exists():
                raise FileExistsError(f"Plot exists: {path}; choose another output directory")
            fig.savefig(path, dpi=180)
            print(path)
        plt.close(fig)


if __name__ == "__main__":
    main()
