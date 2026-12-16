"""Regenerate the two OSD comparisons, including separate candidate budgets."""

import argparse
import csv
import json
from pathlib import Path
import numpy as np

from run_curves import PROB, OUT, ROOT, METHODS, design, raw_lcosd
from pack import read
from summary import compare, save, wilson
import plot
from plot import plt, code
from matplotlib.ticker import NullFormatter


def recommended(c):
    return "B128" if c == "gross" else "C64"


def stats(src, out):
    measures = []
    paired = []
    original = {(r["code"], r["method"]): r for r in csv.DictReader((ROOT / "benchmark.csv").open())}
    shards = list(map(json.loads, (src / "manifest.jsonl").read_text().splitlines()))
    total = 0
    triggers = 0
    reuse = 0
    for c, p, n, seed, old, archive in design():
        bp, arms, _, _ = read(ROOT, "main", c, p)
        bp = bp[:n]
        failed = bp[:, 1].astype(bool)
        nf = int(failed.sum())
        direct = int(bp[~failed, 0].sum())
        assert nf + direct == int(bp[:, 0].sum())
        part = [d for d in shards if d["code"] == c and d["p"] == p]
        assert [d["start"] for d in sorted(part, key=lambda d: d["start"])] == list(range(0, n, 1000))
        assert all(
            (d["seed"], d["count"], d["source"], d["first_new"]) == (seed, 1000, archive, old) for d in part
        )
        with np.load(src / "frames" / f"{c}_p{p:02d}.npz") as z:
            y = z["wrong"]
        assert y.shape == (nf, 4) and np.isin(y, [0, 1]).all()
        past = raw_lcosd(c, p, bp[:old], archive)
        assert np.array_equal(past, y[: len(past), 3])
        reuse += len(past)
        total += n
        triggers += nf
        obs = {k: arms[k][:nf, 0] for k in ("CorePW", "C64", "B128")}
        obs.update(zip(("qOSD0", "qOSD7", "qOSD10", "LCOSD"), y.T))
        key = dict(code=c, p=p / 100, seed=seed, frames=n, trigger=nf, direct=direct)
        for m, L in METHODS.items():
            wrong = obs[m]
            if p == 10 and (c, m) in original:
                z = original[c, m]
                n0 = int(z["frames"])
                assert n0 <= n
                fail0 = int(failed[:n0].sum())
                assert int(wrong[:fail0].sum() + bp[:n0, 0].sum() - fail0) == int(z["errors"])
            err = int(wrong.sum()) + direct
            lo, hi = wilson(err, n)
            measures.append(
                dict(
                    **key,
                    method=m,
                    L=L,
                    errors=err,
                    LER=err / n,
                    lo95=lo,
                    hi95=hi,
                    zero_upper95=1 - 0.05 ** (1 / n) if err == 0 else "",
                    scores_per_frame=L * nf / n,
                )
            )
        for a in ("CorePW", "C64", "B128"):
            for b in ("qOSD7", "LCOSD", "qOSD10", "qOSD0"):
                paired.append(dict(**compare(key, a, b, obs[a], obs[b]), L_a=METHODS[a], L_b=METHODS[b]))
    assert total == 1000 * len(shards)
    print(
        "points",
        len(measures) // len(METHODS),
        "frames",
        total,
        "triggers",
        triggers,
        "LCOSD archived",
        reuse,
        "new",
        triggers - reuse,
    )
    save(out / "summary.csv", measures)
    save(out / "paired.csv", paired)
    return {(r["code"], round(r["p"] * 100), r["method"]): r for r in measures}


# Markers are hollow and nested so nearby curves can still be distinguished.
STYLE = {
    "P3": ("#037E75", "o", "-", 7.8),
    "LCOSD": ("#D35926", "s", (0, (4, 2)), 5.3),
    "qOSD7": ("#3B5EAA", "^", (0, (5, 2, 1, 2)), 6.8),
    "qOSD10": ("#892C78", "x", ":", 5.8),
    "CorePW": ("#586574", "D", "--", 5.3),
    "qOSD0": ("#9C7810", "+", (0, (2, 2)), 6.2),
}
LABEL = {
    "P3": "P3  ·  128",
    "LCOSD": "BP-LCOSD  ·  128",
    "qOSD7": "BP-qOSD-7  ·  128",
    "qOSD10": "BP-qOSD-10  ·  1,024",
    "CorePW": "CorePW  ·  128",
    "qOSD0": "BP-qOSD-0  ·  1",
}


def draw(ax, x, rows, m):
    color, marker, ls, size = STYLE[m]
    y = [r["LER"] or np.nan for r in rows]
    ax.plot(
        x,
        y,
        color=color,
        marker=marker,
        markersize=size,
        ls=ls,
        label=LABEL[m],
        mfc="none",
        mew=1.4,
        lw=2.1 if m == "P3" else 1.55,
        clip_on=False,
    )
    for p, r in zip(x, rows):
        if not r["errors"]:
            ax.plot(
                [p],
                [r["zero_upper95"]],
                marker="v",
                mfc="none",
                ms=size + 2,
                color=color,
                mew=1.5,
                clip_on=False,
            )


def channel(table):
    fig, axes = plt.subplots(2, 4, figsize=(15, 8.1))
    ids = ["P3", "LCOSD", "qOSD7", "qOSD10"]
    for i, c in enumerate(("u9", "u11", "u13", "gross", "r9", "r11", "r13")):
        ax = axes.flat[i]
        name = recommended(c)
        n = table[c, 10, name]["frames"]
        ax.set(xscale="log", yscale="log", title=f"{code(c)}   ·   {name}   /   N = {n:,}")
        for m in ids:
            draw(ax, np.array(PROB) / 100, [table[c, p, name if m == "P3" else m] for p in PROB], m)
        ax.set_xlim(0.0475, 0.127)
        ax.set_xticks([p / 100 for p in PROB], [".05", ".07", ".10", ".12"])
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_xlabel("Physical error rate  p")
        ax.margins(y=0.12)
        if i % 4 == 0:
            ax.set_ylabel("Logical error rate")
    ax = axes.flat[7]
    ax.axis("off")
    ax.text(0.04, 0.94, "Reading the curves", fontsize=12, fontweight="bold")
    ax.text(
        0.04,
        0.84,
        "U    Unrotated surface\nR    Rotated surface\nBB  Gross  [[144, 12, 12]]\n\nLegend counts are Pauli scores\nper failed BP frame. Only qOSD-10\nuses the larger budget.\n\nOpen downward triangles indicate\nzero errors at the one-sided 95%\nupper bound. Lines stop at zeros.",
        va="top",
        fontsize=10,
        linespacing=1.36,
    )
    plot.finish(
        fig,
        "11_osd_vs_p",
        "BP-GCD and OSD   /   logical error rate versus physical error rate",
        "Same frames and QNMS posterior    ·    seed 2026    ·    Tmax = 8, α = 0.625    ·    Pauli weight    ·    LCOSD δ = 8    ·    no candidate stopping",
        4,
    )


def distance(table):
    fig, axes = plt.subplots(1, 2, figsize=(13.6, 5.9))
    ds = list(range(5, 16, 2))
    for ax, tag, desc in zip(axes, "ur", ("Unrotated", "Rotated")):
        ax.set(yscale="log", xticks=ds, xlabel="Surface code distance", title=desc + "   /   C64")
        for m in ("P3", "LCOSD", "qOSD7", "qOSD10", "CorePW", "qOSD0"):
            draw(ax, ds, [table[f"{tag}{d}", 10, "C64" if m == "P3" else m] for d in ds], m)
        ax.set_ylim(0.005, 1.0)
        ax.set_ylabel("Logical error rate")
    plot.finish(
        fig,
        "12_osd_distance",
        "Distance sweep   /   p = 0.10, matched samples within each distance",
        "Seed 2026   ·   Tmax = 8, α = 0.625   ·   N in thousands for d = 5, 7, 9, 11, 13, 15    U   20 / 20 / 20 / 10 / 10 / 5     R   12 / 12 / 12 / 12 / 12 / 5",
        3,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", type=Path, default=OUT)
    ap.add_argument("--out", type=Path, default=OUT)
    a = ap.parse_args()
    plot.out = a.out / "figures"
    plot.out.mkdir(exist_ok=True, parents=True)
    table = stats(a.src, a.out)
    channel(table)
    distance(table)
    print("Archive checks and plots PASS")
