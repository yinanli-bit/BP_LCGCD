"""Publication figures for HW-P2. Pass a fresh --out to regenerate."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import NullFormatter, PercentFormatter, ScalarFormatter
import numpy as np

D = [5, 7, 9, 11, 13]
P = [0.03, 0.05, 0.07, 0.10]
C = ["#127568", "#d55c21", "#335f9e", "#765091", "#bd841b", "#596679", "#192f51"]
M = ["o", "s", "D", "^", "v", "x", "P"]
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#acb8c4",
        "axes.titleweight": "bold",
        "text.color": C[6],
        "axes.labelcolor": C[6],
        "xtick.color": "#41566a",
        "ytick.color": "#41566a",
        "grid.color": "#dee5ec",
        "grid.linewidth": 0.65,
        "axes.axisbelow": True,
        "axes.grid": True,
        "legend.frameon": False,
        "pdf.fonttype": 42,
        "axes.titlepad": 9,
    }
)


def rows(name):
    with (root / (name + ".csv")).open() as f:
        yield from csv.DictReader(f)


def get(name, d, p=0.1, l=128, group="B", k="LER"):
    return float(db[group, d, p, name, l][k])


def style(i):
    return dict(
        lw=1.7,
        ls=["-", "-", "--", "-.", ":", "--", ":"][i],
        marker=M[i],
        ms=5.8,
        color=C[i],
        markerfacecolor="white" if i in [1, 2, 4] else C[i],
        mew=1.2,
    )


def panel(title, note, keys, n=1, blocks=False):
    h = 1.58 + 3.43 * n
    fig, axes = plt.subplots(n, 3, figsize=(13.2, h), squeeze=False)
    fig.subplots_adjust(
        left=0.074, right=0.976, bottom=0.72 / h, top=1 - 1.65 / h, hspace=0.56, wspace=0.32
    )
    fig.text(0.036, 1 - 0.16 / h, title, size=17, va="top", weight="bold")
    fig.text(0.037, 1 - 0.51 / h, note, size=10, va="top", color="#46596a")
    handles = [
        Patch(color=C[i], label=k) if blocks else Line2D([], [], label=k, **style(i)) for k, i in keys
    ]
    if keys:
        fig.legend(
            handles=handles,
            loc="upper left",
            bbox_to_anchor=(0.03, 1 - 0.76 / h),
            ncol=len(keys),
            columnspacing=1.45,
        )
    return fig, axes.flatten()


def physical(ax):
    ax.set_xscale("log")
    ax.set_xticks(P, [".03", ".05", ".07", ".10"])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("Physical error probability  p")
    ax.set_xlim(0.027, 0.112)


def dist(ax):
    ax.set_xticks(D)
    ax.set_xlabel("Code distance  d")


def ler(ax, x, y, i):
    ax.set_yscale("log")
    ax.set_ylabel("LER")
    y = np.array(y)
    assert (y >= 0).all()
    ax.plot(x, np.where(y > 0, y, np.nan), **style(i))


def finish(fig, name):
    for ax in fig.axes:
        if ax.get_xlabel().startswith("Physical"):
            assert ax.get_xscale() == "log"
        if "LER" in ax.get_ylabel():
            assert ax.get_yscale() == "log"
    for fmt in ("png", "pdf"):
        with (dest / f"{name}.{fmt}").open("xb") as f:
            fig.savefig(
                f,
                format=fmt,
                dpi=320 if fmt == "png" else 300,
                metadata={"CreationDate": None} if fmt == "pdf" else None,
            )
    plt.close(fig)
    print(name, flush=True)


def performance():
    methods = [
        ("Four · 6 bit", "four6", 4),
        ("Exact SWT", "exact_swt", 128),
        ("ORB", "orb", 128),
        ("LC-GCD", "LCGCD", 128),
        ("LCOSD", "LCOSD", 128),
        ("QNMS", "QNMS", 0),
    ]
    fig, axes = panel(
        "Decoder performance on planar Surface Codes",
        "Single-alpha QNMS, T = 8   /   Four uses 4 candidates, all other lists use 128   /   gaps denote 0 observed errors, see lower right",
        [(s, i) for i, (s, _, _) in enumerate(methods)],
        2,
    )
    notes = []
    for d, ax in zip(D, axes):
        n = int(get("four6", d, l=4, k="frames"))
        for i, (label, name, l) in reversed(list(enumerate(methods))):
            y = [get(name, d, p, l) for p in P]
            ler(ax, P, y, i)
            if 0 in y:
                ps = ", ".join(f"{p:.2f}" for p, v in zip(P, y) if not v)
                notes.append(f"d{d}   {label}   p = {ps}    0/{n:,}")
        physical(ax)
        ax.set_title(f"d{d}    /    N = {n:,}")
        ax.set_ylim(2e-5, 1.6)
    ax = axes[-1]
    ax.axis("off")
    ax.text(0, 0.98, "Zero-error observations", weight="bold", size=12, va="top")
    ax.text(0, 0.83, "\n".join(notes), size=9, linespacing=1.65, va="top")
    ax.text(
        0,
        0.23,
        "One-sided 95% upper bound\n0/10,000    3.00 × 10⁻⁴\n0/20,000    1.50 × 10⁻⁴",
        size=9.5,
        va="top",
    )
    finish(fig, "01_decoders")

    keys = [("Four · 6 bit", 0), ("Exact SWT", 1), ("ORB", 2), ("LC-GCD", 3), ("LCOSD", 4)]
    fig, axes = panel(
        "Distance scaling at high load",
        "p = 0.10   /   seed 2026 and independent seed 4501   /   20k frames per point through d9, 10k at d11 and d13",
        keys,
    )
    for ax, group in zip(axes, ["B", "validation"]):
        for i, (_, name, l) in enumerate(methods[:-1]):
            ler(ax, D, [get(name, d, l=l, group=group) for d in D], i)
        ax.set_title("Common frames" if group == "B" else "Independent check")
        ax.set_ylim(0.006, 0.48)
        dist(ax)
    ax = axes[-1]
    for i, (_, name, l) in enumerate(methods[:-1]):
        ax.plot(D, [get(name, d, l=l, group="validation", k="all_mean") for d in D], **style(i))
    ax.set_title("Independent check   /   work")
    ax.set_ylabel("Candidates per frame")
    dist(ax)
    finish(fig, "02_scaling")


def workload():
    keys = [("Four · L4", "four6", 4), ("Early · L128", "early6", 128), ("ORB · L128", "orb", 128)]
    fig, axes = panel(
        "Realized search work and tail risk",
        "p sweep at d9, then distance sweep at p = 0.10   /   N = 20k through d9, 10k above   /   identical curves can overlap",
        [(a, i) for i, (a, _, _) in enumerate(keys)],
    )
    for i, (_, a, l) in enumerate(keys):
        axes[0].plot(P, [get(a, 9, p, l, k="all_mean") for p in P], **style(i))
        axes[1].plot(D, [get(a, d, l=l, k="conditional_mean") for d in D], **style(i))
    physical(axes[0])
    dist(axes[1])
    for ax, t in zip(axes, ["d9   /   all frames", "BP failures only"]):
        ax.set_ylabel("Mean candidates")
        ax.set_title(t)
        ax.set_yscale("log")
        ax.set_ylim(0.5, 200)
    ax = axes[2]
    for i, k in enumerate(["p50", "p95", "p99", "maximum"]):
        ax.plot(D, [get("early6", d, k=k) for d in D], label=k.upper(), **style(i))
    ax.legend(fontsize=8, loc="center right")
    ax.set_title("Early   /   BP failures only")
    ax.set_ylabel("Candidates")
    dist(ax)
    finish(fig, "03_work")
    fig, axes = panel(
        "Logical error versus realized search",
        "p = 0.10   /   20k frames through d9, 10k above   /   connected points use L = 16, 64, 128 and 256",
        [("Four", 0), ("Exact SWT", 1), ("ORB", 2), ("sLWO", 3), ("Chase", 4), ("LCOSD", 6)],
    )
    for ax, d in zip(axes, [5, 9, 13]):
        for i, name in [
            (1, "exact_swt"),
            (2, "orb"),
            (3, "shift"),
            (4, "chase"),
            (6, "LCOSD"),
            (0, "four6"),
        ]:
            ls = [16, 64, 128, 256] if i in (1, 2) else [4 if not i else 128]
            ler(ax, [get(name, d, l=l, k="all_mean") for l in ls], [get(name, d, l=l) for l in ls], i)
        ax.set_title(f"d{d}")
        ax.set_xscale("log")
        ax.set_xlabel("Mean candidates per frame")
        if d == 5:
            ax.set_yticks([0.06, 0.07, 0.08, 0.09, 0.10], ["6%", "7%", "8%", "9%", "10%"])
            ax.yaxis.set_minor_formatter(NullFormatter())
    finish(fig, "04_tradeoff")


def distribution():
    fig, axes = panel(
        "Where the winner and first correct recovery appear",
        "p = 0.10   /   cumulative share of BP failures   /   missing share at the final index gives the miss rate",
        [("Four", 0), ("Exact SWT", 1), ("ORB", 2), ("sLWO", 3), ("Chase", 4)],
        2,
    )
    hist = defaultdict(lambda: np.zeros(128))
    for row in rows("B/histograms"):
        if (
            float(row["p"]) != 0.1
            or int(row["L"]) not in [4, 128]
            or row["metric"] not in ("best", "first")
            or row["value"] == "miss"
        ):
            continue
        hist[int(row["d"]), row["method"], row["metric"]][int(row["value"]) - 1] = int(row["count"])
    for j, d in enumerate([5, 9, 13]):
        n = int(get("orb", d, k="bp_failed"))
        for ax, k in zip([axes[j], axes[j + 3]], ["best", "first"]):
            for i, name in enumerate(["four6", "exact_swt", "orb", "shift", "chase"]):
                l = 4 if not i else 128
                ax.step(
                    np.arange(1, l + 1),
                    hist[d, name, k][:l].cumsum() / n,
                    where="post",
                    markevery=[0, 3] if not i else [0, 7, 31, 127],
                    **style(i),
                )
            ax.set_title(f"d{d}   /   {'Winner' if k == 'best' else 'First correct'}   (n = {n:,})")
            ax.set_xscale("log", base=2)
            ax.set_xticks([1, 2, 4, 8, 16, 32, 64, 128])
            ax.xaxis.set_major_formatter(ScalarFormatter())
            ax.set_xlabel("Index")
            ax.set_ylim(0, 1.05)
            ax.set_ylabel("Share of searches")
            ax.yaxis.set_major_formatter(PercentFormatter(1, 0))
    finish(fig, "05_positions")


def causes():
    fig, axes = panel(
        "Sources of logical failure at p = 0.10",
        "20k frames through d9, 10k above   /   columns show shares of errors   /   total errors printed above each column",
        [("Wrong BP return", 6), ("No hit", 1), ("Hit, wrong selection", 0)],
        blocks=True,
    )
    for ax, name, l, label in zip(
        axes, ["exact_swt", "orb", "four6"], [128, 128, 4], ["Exact SWT", "Center ORB", "Four"]
    ):
        n = np.array([get(name, d, l=l, k="errors") for d in D])
        y = np.zeros(5)
        for field, i in [("direct_wrong", 6), ("misses", 1), ("hit_wrong", 0)]:
            h = np.array([get(name, d, l=l, k=field) for d in D]) / n
            ax.bar(D, h, bottom=y, color=C[i], width=1.35)
            y += h
        for d, v in zip(D, n):
            ax.text(d, 1.025, f"{int(v):,}", ha="center", size=9)
        ax.set_ylim(0, 1.13)
        ax.set_title(label)
        dist(ax)
        ax.set_ylabel("Share of errors")
        ax.yaxis.set_major_formatter(PercentFormatter(1, 0))
    finish(fig, "06_failures")
    names = ["four6", "exact_swt", "orb", "shift", "chase"]
    fig, axes = panel(
        "Coverage, oracle floor and reference retention",
        "p = 0.10   /   20k frames through d9, 10k above   /   retention compares each list against Exact at its own cap",
        [(s, i) for i, s in enumerate(["Four", "Exact SWT", "ORB", "sLWO", "Chase"])],
    )
    for ax, k, t in zip(
        axes,
        ["hit_rate", "oracle_LER", "retention"],
        ["Correct logical class", "Oracle LER", "Exact winner in list"],
    ):
        for i, name in enumerate(names):
            y = [get(name, d, l=4 if i == 0 else 128, k=k) for d in D]
            if k == "oracle_LER":
                ler(ax, D, y, i)
            else:
                ax.plot(D, y, **style(i))
        if k == "oracle_LER":
            ax.text(
                0.04,
                0.08,
                "Four at d7, d9    0/20,000\nFour at d11, d13    0/10,000",
                transform=ax.transAxes,
                fontsize=8.5,
            )
        else:
            ax.set_ylabel("Share of BP failures")
            ax.yaxis.set_major_formatter(PercentFormatter(1, 0))
        dist(ax)
        ax.set_title(t)
    finish(fig, "07_coverage")


def studies():
    fig, axes = panel(
        "Fixed basis, local repair and logical class scoring",
        "A   /   p = 0.10   /   L = 128, early stop off   /   20k frames through d9, 10k above   /   R4 denotes radius-4 repair",
        [],
    )
    for ax, items, title in zip(
        axes,
        [
            ["exact_swt", "center_swt", "r4_swt", "centerR4_swt"],
            ["exact_swt", "exact_pw", "exact_mass", "exact_vote"],
            ["anchor_swt", "majority", "sector", "ensemble"],
        ],
        [
            "Edge, center, R4, center + R4",
            "SWT, PW, mass, SWT + votes",
            "SWT, majority, straight, ensemble",
        ],
    ):
        for name, i in zip(items, [1, 2, 3, 0]):
            ler(ax, D, [get(name, d, group="A") for d in D], i)
        ax.legend(
            handles=[
                Line2D([], [], label=k, **style(i)) for k, i in zip(title.split(", "), [1, 2, 3, 0])
            ],
            loc="lower center",
            bbox_to_anchor=(0.50, 1.04),
            ncol=2,
            fontsize=8.5,
            columnspacing=1.1,
        )
        dist(ax)
    finish(fig, "08_ablation")
    fig, axes = panel(
        "Top-q, weight cap and reliability precision",
        "Screening seed 3403   /   p = 0.10   /   N = 4,000   /   first panel uses L = 64, middle L = 128, right L = 4",
        [(f"d{d}", i) for i, d in enumerate([5, 7, 9, 13])],
    )
    for ax, names, l, title, labels in zip(
        axes,
        [["q8", "q12", "orb"], ["h2", "orb", "shift", "chase"], ["cuts4", "cuts6", "cuts8", "cuts0"]],
        [64, 128, 4],
        ["ORB by rank window", "Order and weight cap", "Four by reliability precision"],
        [
            ["8 / 3", "12 / 3", "16 / 4"],
            ["ORB-2", "ORB-4", "Shift-4", "Chase-2"],
            ["4", "6", "8", "float"],
        ],
    ):
        for i, d in enumerate([5, 7, 9, 13]):
            ler(ax, range(len(names)), [get(name, d, l=l, group="tune") for name in names], i)
        ax.set_xticks(range(len(names)), labels)
        ax.set_title(title, fontsize=10)
        ax.set_xlabel({64: "q / h", 128: "Order and h", 4: "Bits"}[l])
    finish(fig, "09_parameters")
    fig, axes = panel(
        "Selecting one stored basis at fixed total budget",
        "C   /   p = 0.10   /   N = 20k at d9, 10k elsewhere   /   ORB lists use L = 128, Four uses L = 4",
        [
            ("ORB sum", 0),
            ("ORB min", 1),
            ("ORB + votes, sum", 2),
            ("ORB + votes, min", 3),
            ("Four sum", 4),
            ("Four min", 6),
        ],
    )
    for ax, d in zip(axes, [5, 9, 13]):
        for i, k, s in [
            (0, "sum", "orb"),
            (1, "min", "orb"),
            (2, "sum", "vote"),
            (3, "min", "vote"),
            (4, "sum", "four"),
            (6, "min", "four"),
        ]:
            x = [1, 4, 8, 16]
            ler(
                ax,
                x,
                [
                    get(
                        ("sum" if m == 1 else k) + str(m) + "_" + s,
                        d,
                        l=4 if s == "four" else 128,
                        group="C",
                    )
                    for m in x
                ],
                i,
            )
        ax.set_xscale("log", base=2)
        ax.set_xticks(x, labels=x)
        ax.set_xlabel("Stored bases  M")
        ax.set_title(f"d{d}")
        if d == 5:
            ax.set_yticks([0.060, 0.061, 0.062, 0.063], ["6.0%", "6.1%", "6.2%", "6.3%"])
            ax.yaxis.set_minor_formatter(NullFormatter())
    finish(fig, "10_multibase")
    fig, axes = panel(
        "Candidate budget and logical error",
        "T = 8   /   20k frames through d9, 10k above   /   center ORB uses q = 16 and h = 4, Exact uses the original basis",
        [("Exact, p = 0.07", 1), ("ORB, p = 0.07", 0), ("Exact, p = 0.10", 3), ("ORB, p = 0.10", 2)],
    )
    for ax, d in zip(axes, [5, 9, 13]):
        limits = [16, 64, 128, 256]
        for p, i in [(0.07, 0), (0.10, 2)]:
            for name, offset in [("exact_swt", 1), ("orb", 0)]:
                ler(ax, limits, [get(name, d, p, l=l) for l in limits], i + offset)
        ax.set_title(f"d{d}")
        ax.set_xlabel("List cap L")
        ax.set_xscale("log", base=2)
        ax.set_xticks(limits, labels=limits)
    finish(fig, "12_budget")


def hardware():
    fig, axes = panel(
        "Structural estimates for four parallel lanes",
        "Analytical model only   /   postprocessing excludes BP and marginal conversion   /   no synthesis or measured clock rate",
        [("Four", 0), ("ORB", 1), ("ORB, M = 16", 2), ("Cover", 3)],
    )
    hw = {(int(r["d"]), r["method"], int(r["M"])): r for r in rows("hardware") if r["lanes"] == "4"}
    for ax, key, title, yl in zip(
        axes,
        ["post_cycles", "pt_bits", "sort_compare"],
        ["Worst schedule", "Dense T and P", "Full bitonic reference"],
        ["Modeled stages and batches", "Matrix bits", "Compare-exchange units"],
    ):
        for i, (a, m) in enumerate([("Four", 1), ("ORB", 1), ("ORB", 16), ("Cover", 1)]):
            y = [int(hw[d, a, m][key]) for d in D]
            ax.plot(D, y, **style(i))
        if key == "pt_bits":
            ax.set_yscale("log")
        ax.set_title(title)
        ax.set_ylabel(yl)
        dist(ax)
    finish(fig, "11_hardware")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    root = args.root
    dest = args.out or root / "figures"
    dest.mkdir(parents=True, exist_ok=False)
    db = {
        (group, int(r["d"]), float(r["p"]), r["method"], int(r["L"])): r
        for group in ["A", "B", "C", "tune", "validation"]
        for r in rows(group + "/summary")
    }
    for fn in (performance, workload, distribution, causes, studies, hardware):
        fn()
