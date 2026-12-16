"""Standalone figures from the public compact result set."""

import os

os.environ.setdefault("MPLBACKEND", "Agg")
import argparse
import csv
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
import numpy as np
from run import ROOT
from pack import read

FONT = "#203247"
COLORS = ["#475976", "#067F80", "#C35B30", "#6550A2", "#B58926", "#B53D6B"]
STYLE = {
    "CorePW": (COLORS[0], "o", "--"),
    "C64": (COLORS[1], "s", "-"),
    "B128": (COLORS[2], "^", "-"),
    "LCOSD": (COLORS[3], "D", ":"),
    "LCGCD": (COLORS[4], "v", ":"),
    "ExactPW": (COLORS[5], "x", "--"),
}
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.labelcolor": FONT,
        "text.color": FONT,
        "axes.titleweight": "bold",
        "axes.titlesize": 11,
        "axes.titlepad": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#adbdc7",
        "xtick.color": FONT,
        "ytick.color": FONT,
        "axes.axisbelow": True,
        "axes.grid": True,
        "grid.color": "#dee6eb",
        "grid.linewidth": 0.7,
        "lines.linewidth": 1.9,
        "lines.markersize": 5.4,
        "legend.frameon": False,
        "pdf.fonttype": 42,
        "axes.formatter.use_mathtext": True,
    }
)


def table(name):
    with (root / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def get(src, stage, code, method, k, p=0.1):
    return float(data[src][stage, code, method, p][k])


def finish(fig, name, title, note, legend=0):
    h = fig.get_figheight()
    fig.suptitle(title, fontsize=15, fontweight="bold", x=0.052, y=1 - 0.13 / h, ha="left")
    if legend:
        handles, labels = fig.axes[0].get_legend_handles_labels()
        fig.legend(
            handles,
            labels,
            ncol=legend,
            loc="upper center",
            bbox_to_anchor=(0.5, 1 - 0.42 / h),
            columnspacing=1.6,
        )
    fig.text(0.052, 0.11 / h, note, fontsize=8.8, color="#496174")
    fig.tight_layout(rect=(0.02, 0.32 / h, 0.995, 1 - (0.84 if legend else 0.48) / h), w_pad=1.6, h_pad=1.5)
    fig.savefig(out / (name + ".pdf"), metadata={"CreationDate": None})
    fig.savefig(out / (name + ".png"), dpi=300)
    plt.close(fig)


def line(ax, x, y, key):
    color, mark, ls = STYLE[key]
    ax.plot(x, y, color=color, marker=mark, ls=ls, label=key, mfc="white", mew=1.6)


def code(c):
    return c.upper() if c != "gross" else "Gross"


def curve():
    xs = np.array([0.05, 0.07, 0.10, 0.12])
    fig, pan = plt.subplots(2, 4, figsize=(14.2, 7.3))
    for i, c in enumerate(["u9", "u11", "u13", "gross", "r9", "r11", "r13"]):
        ax = pan.flat[i]
        n = get("summary", "main", c, "CorePW", "frames")
        ax.set(xscale="log", yscale="log", title=f"{code(c)}    /    {int(n):,} frames")
        for m in ["CorePW", "C64", "B128"]:
            y = np.array([get("summary", "main", c, m, "ler", p) for p in xs])
            z = y == 0
            line(ax, xs, np.where(z, np.nan, y), m)
            if z.any():
                ax.scatter(
                    xs[z],
                    [1 - 0.05 ** (1 / n)] * z.sum(),
                    marker="v",
                    s=62,
                    facecolors="none",
                    edgecolors=STYLE[m][0],
                    linewidths=1.6,
                )
        ax.set_xticks(xs, [".05", ".07", ".10", ".12"])
        ax.xaxis.set_minor_formatter(NullFormatter())
        if i % 4 == 0:
            ax.set_ylabel("Logical error rate")
        ax.set_xlabel("Physical error rate")
    ax = pan.flat[7]
    ax.axis("off")
    ax.text(0.05, 0.86, "Zero observed errors", weight="bold", fontsize=12)
    ax.text(
        0.05,
        0.75,
        "Open downward triangles show\na one-sided 95% upper limit.\n\nU11   C64, B128\nU13   C64, B128\n\nAll four at p = .05. Coincident\nlimits are drawn on top of\neach other.",
        va="top",
        linespacing=1.35,
    )
    finish(
        fig,
        "01_channel",
        "Channel sweep   /   matched BP failures and 128 Pauli scores",
        "Seed 2026    ·    U unrotated, R rotated    ·    bounded QNMS, 8 rounds, α = 0.625    ·    16 stored, 8 active per axis",
        3,
    )


def distance():
    ds = [5, 7, 9, 11, 13, 15]
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.85))
    for ax, a, label in zip(axs, "ur", ["Unrotated", "Rotated"]):
        for m in ["ExactPW", "LCGCD", "CorePW", "C64", "B128", "LCOSD"]:
            line(ax, ds, [get("benchmark", "benchmark", a + str(d), m, "ler") for d in ds], m)
        ax.set(title=label, xticks=ds, yscale="log", xlabel="Distance", ylabel="Logical error rate")
    finish(
        fig,
        "02_distance",
        "Reference decoders   /   common frame prefixes at p = 0.10",
        "Seed 2026   ·   L = 128, PW   ·   U frames in thousands by distance    20 / 20 / 20 / 10 / 10 / 5       R    12 / 12 / 12 / 5 / 5 / 5",
        6,
    )


def failure():
    fig, axs = plt.subplots(1, 4, figsize=(13, 4.7))
    for ax, c in zip(axs, ["u13", "u15", "r13", "gross"]):
        ms = ["CorePW", "C64", "B128"]
        b = np.zeros(3)
        for k, t, col in zip(
            ["misses", "hit_wrong", "bp_wrong"],
            ["List miss", "Hit, wrong choice", "BP direct error"],
            [COLORS[2], COLORS[0], COLORS[4]],
        ):
            y = np.array([get("summary", "holdout", c, m, k) for m in ms])
            ax.bar(ms, y, bottom=b, label=t, color=col, width=0.64)
            b += y
        for i, v in enumerate(b):
            ax.text(i, v * 1.02, str(int(v)), ha="center", size=9)
        ax.set_ylim(0, max(b) * 1.16)
        ax.set_title(code(c))
    axs[0].set_ylabel("Logical failures")
    finish(
        fig,
        "03_failures",
        "Which failures remain?   /   coverage and decision errors",
        "Independent seed 6501    ·    p = .10, 20,000 frames per panel    ·    L = 128, PW    ·    height labels count all failures",
        3,
    )


def pareto():
    fig, axs = plt.subplots(1, 3, figsize=(13.5, 5.25))
    hw = {
        (r["code"], r["method"]): int(r["levels"])
        for r in table("hardware")
        if r["lanes"] == "16" and r["bases_per_axis"] == "4"
    }
    for ax, c in zip(axs, ["u15", "r13", "gross"]):
        b = c == "gross"
        sets = [
            ("CorePW", ["CorePW"]),
            ("ORB + touched LC", ["BP96", "BP128", "BP160"] if b else ["CP32", "CP64", "CP96"]),
            ("Directed join", ["B64", "B128", "BFull"] if b else ["C64"]),
            ("Half list", ["Bshort" if b else "Cshort"]),
        ]
        for i, (label, ms) in enumerate(sets):
            xy = [(hw[c, m], get("summary", "cost", c, m, "ler"), m) for m in ms]
            ax.scatter(
                [x for x, y, m in xy],
                [y for x, y, m in xy],
                s=54,
                marker="osD^"[i],
                color=COLORS[i],
                label=label,
            )
            for x, y, m in xy:
                offsets = {
                    "Cshort": (-34, -11),
                    "C64": (6, -11),
                    "Bshort": (5, 6),
                    "B128": (7, -6),
                    "BP96": (3, 7),
                    "BP128": (5, 3),
                    "BP160": (-44, -11),
                    "B64": (5, -15),
                    "CorePW": (-45, 7),
                }
                dx, dy = offsets.get(m, (5, 6))
                ax.annotate(m, (x, y), xytext=(dx, dy), textcoords="offset points", fontsize=8.8)
        ax.set(title=code(c), yscale="log", xlabel="Estimated logic stages", xlim=(260, 1010))
        ax.margins(y=0.21)
    axs[0].set_ylabel("Logical error rate")
    finish(
        fig,
        "04_tradeoff",
        "Performance and scheduled depth   /   a resource model",
        "Seed 6502    ·    p = .10, 16,000 frames    ·    4 engines per axis, 16 local lanes    ·    L = 128 except short lists (64)    ·    no synthesis",
        4,
    )


def bases():
    fig, axs = plt.subplots(1, 3, figsize=(12.7, 4.8))
    x = np.array([1, 2, 4, 8, 16])
    for ax, c in zip(axs, ["u13", "r13", "gross"]):
        for i, (k, label) in enumerate(
            [("Rnd", "Original"), ("Comp", "Complement"), ("Bal", "Balanced"), ("RM", "Repaired RM")]
        ):
            ax.plot(
                x,
                [get("summary", "paper", c, k + "M" + str(m), "ler") for m in x],
                color=COLORS[i],
                marker="os^D"[i],
                label=label,
            )
        ax.set(title=code(c), xlabel="Stored bases per axis", xscale="log", yscale="log")
        ax.set_xticks(x, [str(i) for i in x])
        ax.xaxis.set_minor_formatter(NullFormatter())
    axs[0].set_ylabel("Logical error rate")
    finish(
        fig,
        "05_bases",
        "Pre-stored matrices   /   choose one by reliability sum",
        "Seed 6302    ·    p = .10, 8,000 frames    ·    128 tails per active basis, 64 retained components, 128 Pauli scores",
        4,
    )


def lc():
    fig, axs = plt.subplots(1, 3, figsize=(13, 5))
    x = np.arange(4)
    for ax, c in zip(axs, ["u13", "r13", "gross"]):
        for j, (k, title) in enumerate([("", "Original"), ("C", "Complement"), ("B", "Balanced")]):
            ms = (
                ["NoLC", "P", "R64", "CorePW"]
                if not k
                else [k + "0", k + "P" + ("64" if k == "B" else ""), k + "64", k + "256"]
            )
            y = [get("summary", "ablate", c, m, "errors") for m in ms]
            ax.bar(x + (j - 1) * 0.26, y, width=0.25, label=title, color=COLORS[j])
        ax.set_xticks(x, ["No LC", "ORB", "Join", "Long¹"])
        ax.set_title(code(c))
    axs[0].set_ylabel("Logical failures")
    finish(
        fig,
        "06_local",
        "Basis choice and local ranking   /   paired ablation",
        "Seed 6301   ·   p = .10, N = 12,000    ·    64 probes/basis except ¹256 (original uses CorePW, others use join)    ·    δ = 12 when enabled",
        3,
    )


def activity():
    fig, axs = plt.subplots(1, 3, figsize=(13, 4.9))
    for ax, k, title in zip(
        axs,
        ["compares", "base_reads", "xors"],
        ["Software comparisons", "Base column reads", "Re-encoding XOR proxies"],
    ):
        labels = ["u9", "u13", "u15", "r13", "gross"]
        for j, m in enumerate(["CorePW", "C64", "B128"]):
            y = [get("work", "holdout", c, m, k) / get("work", "holdout", c, "CorePW", k) for c in labels]
            ax.bar(np.arange(len(labels)) + 0.26 * (j - 1), y, 0.25, label=m, color=COLORS[j])
        ax.set_xticks(range(len(labels)), list(map(code, labels)))
        ax.set_title(title)
    axs[0].set_ylabel("Per trigger, relative to CorePW")
    finish(
        fig,
        "07_work",
        "Work per failed BP frame   /   changes in routing and selection",
        "Seed 6501    ·    p = .10, 20,000 frames    ·    excludes syndrome formation, activation routing, anchor and final scoring    ·    L = 128",
        3,
    )


def positions():
    fig, axs = plt.subplots(2, 3, figsize=(12.5, 7))
    for i, c in enumerate(["u13", "r13", "gross"]):
        bp, obs, _, _ = read(root, "holdout", c, 10)
        for j, tag in enumerate(["Selected", "First correct"]):
            ax = axs[j, i]
            for m in ["CorePW", "C64", "B128"]:
                x = np.arange(1, 129)
                prob = np.bincount(obs[m][:, 2 + j], minlength=129)[1:].cumsum() / len(obs[m])
                color, mk, ls = STYLE[m]
                ax.step(x, prob, where="post", label=m, ls=ls, color=color)
            ax.set(
                xscale="log",
                ylim=((0.945, 1.004) if j == 1 and c != "gross" else (0.65, 1.025)),
                title=f"{code(c)}   /   {tag}",
            )
            ax.set_xticks([1, 2, 4, 8, 16, 32, 64, 128], [str(2**b) for b in range(8)])
            if i == 0:
                ax.set_ylabel("Fraction of triggers")
            if j:
                ax.set_xlabel("Position in the scored list")
    finish(
        fig,
        "08_positions",
        "Candidate order   /   cumulative fraction of triggered frames",
        "Seed 6501    ·    p = .10, N = 20,000    ·    first-correct curves include misses in the denominator and can end below 1",
        3,
    )


def gates():
    fig, axs = plt.subplots(1, 2, figsize=(12.4, 4.65))
    for ax, prefix in zip(axs, ["u", "r"]):
        codes = [prefix + str(i) for i in range(5, 16, 2)] + ["gross"]
        for i, k in enumerate(["scores_mean", "p50", "p95", "p99"]):
            ys = [get("summary", "holdout", c, "Bgate" if c == "gross" else "Cgate", k) for c in codes]
            ax.plot(
                list(map(code, codes)),
                ys,
                marker="os^D"[i],
                ls=["-", "--", ":", "-."][i],
                label=["Mean", "P50", "P95", "P99"][i],
                color=COLORS[i],
            )
        ax.set_title("Unrotated + BB" if prefix == "u" else "Rotated + BB")
        ax.set_ylim(113, 129)
    axs[0].set_ylabel("Pauli scores per trigger")
    finish(
        fig,
        "09_gate",
        "Skipping exact anchor repeats   /   tail work stays near 128",
        "Seed 6501    ·    p = .10, 10k frames at d5/7 and 20k elsewhere    ·    Cgate on surface, Bgate on Gross    ·    no heuristic stop",
        4,
    )


def resource():
    fig, axs = plt.subplots(1, 3, figsize=(12.5, 4.9))
    hw = table("hardware")
    for ax, c in zip(axs, ["u13", "r13", "gross"]):
        for m in ("CorePW", "C64", "B128"):
            r = [r for r in hw if r["code"] == c and r["method"] == m and r["lanes"] == "16"]
            line(
                ax,
                [
                    int(z["rank_units"])
                    + int(z["local_units"])
                    + int(z["table_units"])
                    + int(z["basis_units"])
                    for z in r
                ],
                [int(z["levels"]) for z in r],
                m,
            )
        ax.set(title=code(c), xlabel="Comparator count proxy", xscale="log", yscale="log")
    axs[0].set_ylabel("Estimated logic stages")
    finish(
        fig,
        "10_schedule",
        "Space and depth   /   replication of basis engines",
        "2, 4, 8 engines per axis   ·   16 lanes each   ·   shared sort for C64/B128   ·   comparator proxy excludes compaction, anchor and final reduction",
        3,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=ROOT)
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    root = args.root
    out = args.out or root / "figures"
    out.mkdir(exist_ok=False, parents=True)
    data = {
        s: {(r["stage"], r["code"], r["method"], float(r["p"])): r for r in table(s)}
        for s in ("summary", "work", "benchmark")
    }
    for f in (curve, distance, failure, pareto, bases, lc, activity, positions, gates, resource):
        f()
        print(f.__name__, "PASS", flush=True)
