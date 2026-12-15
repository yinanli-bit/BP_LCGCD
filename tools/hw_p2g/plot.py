"""Create deterministic publication figures from the compact integer observations."""

import argparse
import csv
from pathlib import Path

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt
from codes import CODES
from matplotlib.ticker import FixedLocator, NullFormatter

NAVY = "#142B46"
BLUE = "#1974B8"
TEAL = "#00836C"
RED = "#D84B37"
GOLD = "#C38215"
PURPLE = "#6849AC"
SLATE = "#758496"
colors = [BLUE, TEAL, RED, GOLD, PURPLE, SLATE, NAVY]
major = ("u9", "r9", "gross")
labels = dict(
    zip(
        CODES,
        ["Planar d5", "Planar d7", "Planar d9", "Rotated d5", "Rotated d7", "Rotated d9", "Gross BB"],
    )
)
short = ["U5", "U7", "U9", "R5", "R7", "R9", "BB"]
mpl.rcParams.update(
    {
        "font.size": 10,
        "font.family": "DejaVu Sans",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.edgecolor": "#b4c3cb",
        "axes.labelcolor": NAVY,
        "axes.titlecolor": NAVY,
        "axes.titleweight": "bold",
        "axes.titlepad": 9,
        "axes.titlesize": 11.5,
        "axes.grid": True,
        "grid.color": "#d9e2eb",
        "grid.alpha": 0.8,
        "grid.linewidth": 0.6,
        "axes.axisbelow": True,
        "text.color": NAVY,
        "xtick.color": NAVY,
        "ytick.color": NAVY,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "legend.frameon": False,
        "legend.fontsize": 9,
        "pdf.fonttype": 42,
        "lines.linewidth": 1.9,
        "lines.markersize": 6,
        "axes.labelsize": 10,
    }
)


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def setup(rows, cols, title, note, height=4.65):
    fig, axs = plt.subplots(rows, cols, figsize=(13.6, height), squeeze=False)
    fig.text(0.04, 1 - 0.32 / height, title, fontsize=16, weight="bold")
    fig.text(0.04, 1 - 0.60 / height, note, fontsize=10.5, color="#47617b")
    fig.subplots_adjust(
        left=0.07, right=0.977, top=1 - 1.18 / height, bottom=0.83 / height, wspace=0.32, hspace=0.55
    )
    return fig, axs.ravel()


def save(fig, name, out):
    fig.savefig(out / (name + ".pdf"), metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(out / (name + ".png"), dpi=300)
    plt.close(fig)
    print(name, flush=True)


def legend(fig, ax, n):
    handles, ls = ax.get_legend_handles_labels()
    fig.legend(handles, ls, loc="lower center", ncol=n, bbox_to_anchor=(0.5, 0.002), columnspacing=2)


def paxis(ax):
    ax.set_xscale("log")
    ax.set_xlim(0.047, 0.106)
    ax.xaxis.set_major_locator(FixedLocator([0.05, 0.07, 0.10]))
    ax.set_xticks([0.05, 0.07, 0.10], ["0.05", "0.07", "0.10"])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("Physical error probability p")


def ler(ax):
    ax.set_yscale("log")
    ax.set_ylabel("Logical error rate")


def title(c):
    return f"{labels[c]}  ·  N = {20000 if c[0] == 'u' else 12000:,}"


def panel(fig, axs, note):
    fig.text(0.5, 0.042, note, ha="center", color="#47617b", fontsize=9)


def run(root, out):
    out.mkdir(exist_ok=False, parents=True)
    db = {
        (s, r["code"], round(100 * float(r["p"])), r["method"]): r
        for s in ["main", "holdout", "gate", "ablation"]
        for r in table(root / s / "summary.csv")
    }

    def val(c, m, key="LER", p=10, s="main"):
        row = db[s, c, p, m]
        if key == "LER" and int(row["errors"]) == 0:
            return np.nan
        return float(row[key])

    ps = [5, 7, 10]
    f, a = setup(
        2,
        4,
        "Logical error rates across seven CSS codes",
        "Independent depolarizing noise   /   QNMS up to 8 iterations, α = 0.625   /   seed 2026   /   fixed sample size per point",
        7.65,
    )
    f.subplots_adjust(wspace=0.42, hspace=0.6, left=0.065, bottom=0.11)
    series = [
        ("QNMS", "QNMS only", SLATE, "x", ":"),
        ("Exact", "Exact · SWT", NAVY, "s", "--"),
        ("LCGCD", "LC-GCD · PW", GOLD, "v", "--"),
        ("LeanPW", "Lean · PW", PURPLE, "^", "-."),
        ("CorePW", "Core · PW", BLUE, "o", "-"),
        ("CondPW", "Conditional · PW", TEAL, "D", ":"),
        ("LCOSD", "Dynamic LCOSD · PW", RED, "P", "-"),
        ("P2", "P2 four6 · 4 slots", "#ad5396", "*", ":"),
    ]
    for ax, c in zip(a, CODES):
        ax.set_title(title(c), fontsize=10.8)
        for m, name, col, mark, ls in series:
            if m == "P2" and not c.startswith("u"):
                continue
            ax.plot(
                np.array(ps) / 100,
                [val(c, m, p=p) for p in ps],
                ls=ls,
                marker=mark,
                c=col,
                mfc="white" if m in ("LeanPW", "CondPW", "Exact") else col,
                label=name,
                ms=5,
                lw=1.6,
            )
        paxis(ax)
        ler(ax)
        ax.set_ylim(1e-4, 1.3)
    a[7].axis("off")
    hh, ll = a[0].get_legend_handles_labels()
    a[7].legend(
        hh, ll, loc="center left", title="128 slots unless noted", fontsize=10, labelspacing=0.72
    )
    save(f, "01_ler", out)
    f, a = setup(
        1,
        2,
        "Independent replication and the residual LCOSD gap",
        "p = 0.10   /   N = 12,000 per code   /   seed 5105   /   128 complete Pauli scores after each BP failure",
        5.0,
    )
    x = np.arange(7)
    for j, (m, name, col, mark) in enumerate(
        [
            ("ExactPW", "Exact", NAVY, "s"),
            ("LeanPW", "Lean", PURPLE, "^"),
            ("CorePW", "Core", BLUE, "o"),
            ("CondPW", "Conditional", TEAL, "D"),
            ("LCOSD", "LCOSD", RED, "P"),
        ]
    ):
        yy = np.array([val(c, m, s="holdout") for c in CODES])
        a[0].scatter(x + (j - 2) * 0.115, yy, c=col, s=39, marker=mark, label=name)
        if j in (2, 3):
            gap = 100 * (yy - np.array([val(c, "LCOSD", s="holdout") for c in CODES]))
            a[1].bar(x + (j - 2.5) * 0.35, gap, width=0.34, color=col)
    ler(a[0])
    a[0].set_title("Pauli-weight selection")
    a[1].set_title("Paired difference from dynamic LCOSD")
    a[1].axhline(0, c=NAVY, lw=1)
    a[1].set_ylabel("Excess failure probability (percentage points)")
    for ax in a:
        ax.set_xticks(x, short)
        ax.grid(axis="x", visible=False)
    legend(f, a[0], 5)
    save(f, "02_replication", out)
    f, a = setup(
        1,
        3,
        "Where the remaining logical errors arise",
        "Main sample   /   p = 0.10   /   128 slots   /   numbers above bars are actual failures   /   selection uses full Pauli weight",
        5.05,
    )
    for ax, c in zip(a, major):
        ms = ["ExactPW", "LeanPW", "CorePW", "CondPW"]
        ax.set_title(title(c))
        x = np.arange(4)
        base = np.zeros(4)
        for col, k, name in [
            (SLATE, "direct_wrong", "BP converged incorrectly"),
            (BLUE, "misses", "Correct class missing"),
            (GOLD, "hit_wrong", "Present but not selected"),
        ]:
            h = np.array([val(c, m, k) for m in ms])
            ax.bar(x, h, bottom=base, color=col, width=0.67, label=name)
            base += h
        for i, h in enumerate(base):
            ax.text(i, h + 0.025 * base.max(), str(int(h)), ha="center", fontsize=9)
        ax.set_xticks(x, ["Exact", "Lean", "Core", "Cond."])
        ax.set_ylim(0, base.max() * 1.19)
        ax.grid(axis="x", visible=False)
        ax.set_ylabel("Logical failures")
    legend(f, a[0], 3)
    save(f, "03_failures", out)
    f, a = setup(
        1,
        3,
        "Soft local constraints at fixed internal and external budgets",
        "p = 0.10   /   N = 10,000 per code   /   16 stored, 8 active bases per axis   /   4,096 partial probes   /   128 full scores",
        4.9,
    )
    for ax, c in zip(a, major):
        x = [0, 4, 8, 12]
        for m, key, name, col, mark in [
            ("", "LER", "SWT", BLUE, "o"),
            ("PW", "LER", "Pauli weight", TEAL, "s"),
            ("", "oracle_LER", "List oracle", GOLD, "^"),
        ]:
            vals = [val(c, "D" + str(i) + m, key, s="ablation") for i in x]
            ax.plot(x, vals, "-o", color=col, label=name) if mark == "o" else ax.plot(
                x, vals, "--", marker=mark, color=col, label=name
            )
        ax.set_title(labels[c])
        ler(ax)
        ax.set_xticks(x)
        ax.set_xlabel("Selected pivot checks δ per axis and basis")
    legend(f, a[0], 3)
    save(f, "04_constraints", out)
    f, a = setup(
        1,
        3,
        "Basis diversity and online selection",
        "p = 0.10   /   N = 10,000 per code   /   fixed 128 slots, no local filter, SWT   /   X and Z banks selected independently",
        4.95,
    )
    for ax, c in zip(a, major):
        for names, col, mark, lab in [
            (["Split", "Fixed4", "Fixed8", "PickAll"], NAVY, "s", "Use first A of A"),
            (["Pick1", "Pick4", "Pick8", "PickAll"], TEAL, "o", "Select A of 16"),
        ]:
            ax.plot(
                [1, 4, 8, 16],
                [val(c, m, s="ablation") for m in names],
                marker=mark,
                color=col,
                label=lab,
            )
        ax.set_title(labels[c])
        ax.set_xticks([1, 4, 8, 16])
        ler(ax)
        ax.set_xlabel("Active bases A per axis")
    legend(f, a[0], 2)
    save(f, "05_bases", out)
    f, a = setup(
        1,
        3,
        "Complete-score budget and measured search work",
        "p = 0.10   /   Core · PW   /   fixed 4,096 internal probes   /   crosses mark heuristic stopping from a 128-slot list",
        4.95,
    )
    for ax, c in zip(a, major):
        ms = ["L16PW", "L32PW", "L64PW", "CorePW", "L256PW"]
        ax.plot(
            [val(c, m, "conditional_mean") for m in ms],
            [val(c, m) for m in ms],
            "-o",
            c=BLUE,
            label="Fixed budget",
        )
        for m, col in [("Stop2", TEAL), ("Stop6", PURPLE)]:
            ax.scatter(
                val(c, m, "conditional_mean"),
                val(c, m),
                marker="x",
                s=58,
                c=col,
                label=m,
                lw=2,
                zorder=4,
            )
        ax.axhline(val(c, "LCOSD"), ls="--", color=RED, label="LCOSD at 128")
        ax.set_title(title(c))
        ler(ax)
        ax.set_xscale("log", base=2)
        ax.set_xticks([16, 32, 64, 128, 256], [16, 32, 64, 128, 256])
        ax.set_xlabel("Mean scores per failed BP frame")
    legend(f, a[0], 4)
    save(f, "06_budget", out)
    f, a = setup(
        1,
        3,
        "Actual work of the fixed and heuristic schedules",
        "Core · PW   /   cap 128   /   direct BP returns contribute zero to the unconditional mean   /   internal work unchanged",
        4.95,
    )
    for ax, c in zip(a, major):
        for m, col in [("CorePW", NAVY), ("Stop2", BLUE), ("Stop6", TEAL)]:
            ax.plot(
                np.array(ps) / 100,
                [val(c, m, "all_mean", p) for p in ps],
                "-o",
                c=col,
                label=m + " · all",
            )
            if m != "CorePW":
                ax.plot(
                    np.array(ps) / 100,
                    [val(c, m, "conditional_mean", p) for p in ps],
                    "--s",
                    mfc="white",
                    c=col,
                    label=m + " · triggered",
                )
        ax.set_title(title(c))
        paxis(ax)
        ax.set_ylim(0, 132)
        ax.set_ylabel("Complete scores per frame")
    legend(f, a[0], 5)
    save(f, "07_search", out)
    f, a = setup(
        1,
        3,
        "Strict block-weight gating preserves the complete-list winner",
        "p = 0.10   /   seed 5105   /   N = 12,000 per code   /   conditional on failed BP   /   dotted line is the ungated budget",
        4.95,
    )
    for ax, c in zip(a, major):
        with np.load(root / "gate" / f"{c}_p10.npz") as g:
            for i, b in enumerate([1, 4, 8]):
                u = g["used"][list(g["methods"]).index("Gate" + str(b))]
                ax.step(
                    np.arange(129),
                    np.cumsum(np.bincount(u, minlength=129)) / len(u),
                    where="post",
                    color=[GOLD, BLUE, TEAL][i],
                    label=f"{b} block" + ("s" if b > 1 else ""),
                )
            ax.set_title(f"{labels[c]}  ·  {len(u):,} triggers")
        ax.axvline(128, c=SLATE, ls=":")
        ax.set_xlim(0, 132)
        ax.set_ylim(0, 1.03)
        ax.set_xticks([0, 16, 32, 64, 96, 128])
        ax.set_xlabel("Evaluated complete candidates")
        ax.set_ylabel("Cumulative fraction")
    legend(f, a[0], 3)
    save(f, "08_gating", out)
    f, a = setup(
        1,
        3,
        "Rank of first hit, selected candidate and duplicate burden",
        "Main sample   /   p = 0.10   /   128 complete scores   /   N = 20,000 (U9), 12,000 (R9, BB)   /   first hit conditional on coverage",
        5.08,
    )
    for ax, c in zip(a, major):
        with np.load(root / "main" / f"{c}_p10.npz") as ar:
            for m, col in [("ExactPW", NAVY), ("CorePW", BLUE), ("CondPW", TEAL)]:
                i = list(ar["methods"]).index(m)
                for field, style in [("first", "--"), ("best", "-")]:
                    u = ar[field][i]
                    u = u[u > 0]
                    ax.step(
                        np.arange(1, 129),
                        np.cumsum(np.bincount(u, minlength=129)[1:]) / len(u),
                        where="post",
                        color=col,
                        ls=style,
                        label=m + " · " + field,
                    )
        ax.set_title(f"{labels[c]}  ·  Core duplicates {val(c, 'CorePW', 'duplicate_mean'):.1f}")
        ax.set_xscale("log", base=2)
        ax.set_xticks([1, 2, 4, 8, 16, 32, 64, 128], [1, 2, 4, 8, 16, 32, 64, 128])
        ax.set_xlabel("List rank")
        ax.set_ylim(0, 1.03)
        ax.set_ylabel("Cumulative fraction")
    legend(f, a[0], 6)
    save(f, "09_positions", out)
    f, a = setup(
        1,
        3,
        "Hardware estimates for three fixed schedules",
        "Four engines per axis where available   /   folded local sorter   /   16 full-score lanes   /   model only, excluding BP and marginal conversion",
        5,
    )
    hw = table(root / "hardware.csv")
    for ax, c in zip(a, major):
        ax.set_title(labels[c])
        x = np.arange(3)
        for i, m in enumerate(["LeanPW", "CorePW", "CondPW"]):
            row = next(
                r
                for r in hw
                if r["code"] == c
                and r["method"] == m
                and r["basis_engines_axis"] == "4"
                and r["full_score_lanes"] == "16"
            )
            y = int(row["estimated_total_stages"])
            ax.bar(i, y, width=0.65, color=[PURPLE, BLUE, TEAL][i])
            ax.text(i, y + 32, f"{y:,}", ha="center")
        ax.set_ylim(0, 2050)
        ax.set_xticks(x, ["Lean", "Core", "Cond."])
        ax.set_ylabel("Estimated schedule stages")
        ax.grid(axis="x", visible=False)
    panel(
        f,
        a,
        "Dense T + P storage for 16 banks per axis      •      U9 334,080 bits      /      R9 103,680 bits      /      Gross 316,800 bits",
    )
    save(f, "10_hardware", out)
    f, a = setup(
        1,
        3,
        "Candidate construction and full-score ablation",
        "p = 0.10   /   N = 10,000 per code   /   fixed 128 slots   /   numbers show failures per 10,000 input frames",
        5.4,
    )
    for ax, c in zip(a, major):
        ms = ["Split", "Pick4", "D0", "D8", "D12", "Diag"]
        mx = np.array(
            [[val(c, m + t, "errors", s="ablation") for t in ("", "PW", "Mix", "Tie")] for m in ms]
        )
        ax.grid(False)
        ax.imshow(mx, aspect="auto", cmap="Blues", alpha=0.84)
        for i, row in enumerate(mx):
            for j, v in enumerate(row):
                ax.text(
                    j,
                    i,
                    f"{v:.0f}",
                    ha="center",
                    va="center",
                    color="white" if v > mx.min() + 0.6 * np.ptp(mx) else NAVY,
                )
        ax.set_xticks(range(4), ["SWT", "PW", "Mix", "Tie"])
        ax.set_yticks(range(len(ms)), ms)
        ax.set_title(labels[c])
    panel(
        f,
        a,
        "D0, D8 and D12 use the same probe set. Diag changes only X/Z pairing from D12. Color scale is local to each panel.",
    )
    save(f, "11_scores", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    run(args.root, args.out or args.root / "figures")
