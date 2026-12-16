"""Recompute performance, workload, paired discordances and baseline linkage from compact evidence."""

import argparse
import csv
import math
import gzip
from pathlib import Path
import numpy as np
from run import ROOT, ARMS, points
from pack import read, plans, COUNTERS, STAGES, TAILS

P2 = Path("results/bp_gcd_hw_phase2/surface-p2-v1")
P2G = Path("results/bp_gcd_hw_phase2_generalized/general-v1")


def save(dest, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with dest.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: format(v, ".10g") if isinstance(v, float) else v for k, v in r.items()})


def wilson(err, n):
    z = 1.959963985
    p = err / n
    h = z * math.sqrt(n * p * (1 - p) + z * z / 4)
    return max(0, (err + z * z / 2 - h) / (n + z * z)), min(1, (err + z * z / 2 + h) / (n + z * z))


def compare(info, a, b, x, y):
    better = int((x < y).sum())
    worse = int((x > y).sum())
    n = info["frames"]
    d = (worse - better) / n
    h = 1.96 * math.sqrt(max(0, worse + better - n * d * d) / (n * (n - 1)))
    # Exact conditional binomial, evaluated backwards from the smaller tail.
    m = better + worse
    k = min(better, worse)
    term = math.exp(math.lgamma(m + 1) - math.lgamma(k + 1) - math.lgamma(m - k + 1) - m * math.log(2))
    total = term
    for j in range(k, 0, -1):
        term *= j / (m - j + 1)
        if term < total * 1e-15:
            break
        total += term
    return dict(
        **info,
        a=a,
        b=b,
        repaired=better,
        introduced=worse,
        delta=d,
        lo=d - h,
        hi=d + h,
        mcnemar=min(1, 2 * total),
    )


def record(info, name, data, extra=None, budget=128):
    used, best, first, dup, pw, minpw = data[:, 1:].T
    w = data[:, 0]
    direct = info["bp_wrong"]
    n = info["frames"]
    err = int(w.sum() + direct)
    lo, hi = wilson(err, n)
    row = dict(
        **info,
        method=name,
        L=0 if name == "QNMS" else budget,
        errors=err,
        ler=err / n,
        lo=lo,
        hi=hi,
        **(extra or {}),
    )
    if name == "QNMS":
        return row
    row.update(scores_mean=used.mean(), scores_all=used.sum() / n)
    for key, val in zip(
        ["p50", "p95", "p99", "max"], np.percentile(used, [50, 95, 99, 100], method="higher")
    ):
        row[key] = val
    if name in ("LCGCD", "LCOSD"):
        return row
    hit = first > 0
    misses = int((~hit).sum())
    row.update(
        misses=misses,
        hit_wrong=err - direct - misses,
        hit_rate=hit.mean(),
        oracle=(direct + misses) / n,
        heavier=int(((w == 1) & hit & (minpw > pw)).sum()),
        duplicate=dup.mean(),
        unique=(used - dup).mean(),
        utilization=(used - dup).mean() / budget,
        mean_best=best.mean(),
        mean_first=first[hit].mean() if hit.any() else "",
    )
    return row


def legacy(root, c, p, bp, arms):
    n = len(bp)
    if c in ("r11", "r13", "r15", "u15"):
        src = "P3-reference"
        ref, data, _, _ = read(root, "reference", c, p)
        n = len(ref)
        assert np.array_equal(bp[:n], ref)
        assert np.array_equal(arms["CorePW"][: len(data["CorePW"])], data["CorePW"])
        old = {k: data[k] for k in ARMS}
    elif c in ("u11", "u13"):
        src = "P2-A"
        rows = {k: [] for k in ["QNMS", *ARMS]}
        for f in sorted((P2 / "A").glob(f"d{c[1:]}_p10_f*.csv.gz")):
            with gzip.open(f, "rt") as z:
                next(z)
                for line in z:
                    fields = line.split(",")
                    name = {"exact_pw": "ExactPW", "exact_swt": "Exact"}.get(fields[1], fields[1])
                    if name in rows:
                        rows[name].append([int(fields[i]) for i in (0, 4, 5, 6, 7, 16, 17)])
        q = np.array(rows.pop("QNMS"))
        assert np.array_equal(q[:, 1], bp[:, 0]) and np.array_equal(q[:, 0], np.arange(n))
        old = {}
        for k, r in rows.items():
            x = np.array(r)
            assert np.array_equal(x[:, 0], np.flatnonzero(bp[:, 1])) and (x[:, 2] == 128).all()
            old[k] = np.column_stack((x[:, 1:5], np.zeros(len(x), int), x[:, 5:]))
    else:
        src = "P2G-main"
        with np.load(P2G / "main" / f"{c}_p10.npz") as z:
            for j, k in enumerate(["bp_wrong", "trigger", "iterations"]):
                assert np.array_equal(bp[:, j], z[k])
            old = {
                k: np.column_stack(
                    [
                        z[j][list(z["methods"]).index(k)]
                        for j in ["wrong", "used", "best", "first", "dup", "weight", "minpw"]
                    ]
                )
                for k in [*ARMS, "CorePW"]
            }
            assert np.array_equal(old.pop("CorePW"), arms["CorePW"])
    m = int(bp[:n, 1].sum())
    print(c, src, n, m, "BP alignment PASS")
    return src, n, {**old, **{k: v[:m] for k, v in arms.items()}}


def stats(root, dest):
    cases = []
    config = []
    baseline = []
    pairs = []
    summary = []
    work = []
    gap = []
    for stage in STAGES:
        spec = plans(stage)
        for name, r in spec.items():
            config.append(dict(stage=stage, method=name, **r))
        for c, p, n, seed, _ in points(stage):
            bp, arms, ws, ts = read(root, stage, c, p)
            nf = int(bp[:, 1].sum())
            direct = int(bp[:, 0].sum()) - nf
            assert n == len(bp) and nf == len(arms["CorePW"])
            info = dict(stage=stage, code=c, p=p / 100, seed=seed, frames=n, trigger=nf, bp_wrong=direct)
            summary.append(record(info, "QNMS", np.ones((nf, 7), int), dict(mean_it=bp[:, 2].mean())))
            for j, (name, a) in enumerate(arms.items()):
                budget = spec[name]["L"] if name in spec else 128
                row = record(info, name, a, budget=budget)
                summary.append(row)
                w = dict(zip(COUNTERS, ws[j] / nf))
                if name in ARMS:
                    work.append(
                        dict(
                            **info,
                            method=name,
                            legacy_patterns=w["probes"],
                            states=w["aux1"] if name.startswith("LC") else "",
                            pool=w["aux2"] if name.startswith("LC") else "",
                        )
                    )
                    continue
                aux1 = w.pop("aux1")
                aux2 = w.pop("aux2")
                if name == "CorePW":
                    w = {k: w[k] for k in ("probes", "nonzero", "flips", "xors")}
                    w.update(compares=aux1, base_reads=aux2)
                else:
                    w.update(
                        compares=sum(w[k] for k in ("rank_cmp", "local_cmp", "base_cmp", "head_cmp")),
                        base_reads=w["reads"] + w["shared"],
                    )
                    if stage == "paper":
                        w.update(maxcover=aux1 / 2, chosen_cover=aux2 / (2 * spec[name]["A"]))
                    if spec[name]["gate"]:
                        prior = arms[list(arms)[j - 1]]
                        assert np.array_equal(a[:, [0, 5, 6]], prior[:, [0, 5, 6]])
                        assert np.array_equal(a[:, 1] - a[:, 4], prior[:, 1] - prior[:, 4])
                w.update(
                    components=budget,
                    probes_all=w["probes"] * nf / n,
                    invalid=0,
                    dropped=w["probes"] - budget,
                    xors_all=w["xors"] * nf / n,
                    reads_all=w["base_reads"] * nf / n,
                )
                for k, x in zip(TAILS, ts[j]):
                    for q, val in zip(("50", "95", "99", "max"), x):
                        w[f"{k}_{q}"] = val
                work.append(dict(**info, method=name, **w))
                if name != "CorePW":
                    pairs.append(compare(info, name, "CorePW", a[:, 0], arms["CorePW"][:, 0]))
                if stage == "holdout" and name == ("B128" if c == "gross" else "C64"):
                    index = np.flatnonzero(bp[:, 1])
                    ref = arms["CorePW"]
                    for typ, select in [
                        ("repair", a[:, 0] < ref[:, 0]),
                        ("regress_miss", (a[:, 0] > ref[:, 0]) & (a[:, 3] == 0)),
                        ("regress_pick", (a[:, 0] > ref[:, 0]) & (a[:, 3] > 0)),
                    ]:
                        for k in np.flatnonzero(select)[:2]:
                            cases.append(
                                dict(
                                    code=c,
                                    seed=seed,
                                    p=p / 100,
                                    frame=index[k],
                                    method=name,
                                    kind=typ,
                                    core_first=ref[k, 3],
                                    core_winner=ref[k, 2],
                                    core_pw=ref[k, 5],
                                    first=a[k, 3],
                                    winner=a[k, 2],
                                    pw=a[k, 5],
                                    correct_min=a[k, 6],
                                )
                            )
            focus = {
                "ablate": [
                    ("C64", "CP"),
                    ("C64", "CP96"),
                    ("B64", "BP64"),
                    ("B64", "BP96"),
                    ("B128", "BP128"),
                    ("B128", "BP160"),
                    ("B128", "BFull"),
                    ("C64", "CFull"),
                    ("C64", "R64"),
                    ("B64", "R64"),
                    ("J", "P"),
                    ("R64", "J"),
                    ("P", "Raw"),
                    ("C64", "C8"),
                    ("B128", "B8"),
                ],
                "cost": [
                    ("C64", "CP32"),
                    ("C64", "CP64"),
                    ("C64", "CP96"),
                    ("C64", "R64"),
                    ("C64", "C8"),
                    ("C64", "Cshort"),
                    ("B64", "BP96"),
                    ("B128", "BP128"),
                    ("B128", "BP160"),
                    ("B128", "BFull"),
                    ("B128", "Bshort"),
                    ("B128", "B64"),
                ],
                "main": [("B128", "B64"), ("C64", "R64"), ("B64", "R64")],
                "paper": [
                    (k + "M16", k + r)
                    for k in ("RM", "Bal", "Rnd", "Comp")
                    for r in ("Min", "Cover", "Risk")
                ],
                "holdout": [("B128", "B64"), ("C64", "B128")],
            }
            for a, b in focus.get(stage, []):
                pairs.append(compare(info, a, b, arms[a][:, 0], arms[b][:, 0]))
            if stage == "ablate":
                for k in "BC":

                    def gain(x, y):
                        return arms[x][:, 0] - arms[y][:, 0]

                    eff = gain(k + "0", k + "64") - gain("NoLC", "R64")
                    diff = eff.sum() / n
                    h = 1.96 * math.sqrt((np.dot(eff.astype(float), eff) - n * diff * diff) / (n * (n - 1)))
                    gap.append(dict(**info, bank=k, extra_gain=diff, lo=diff - h, hi=diff + h))
            if stage == "main" and p == 10:
                src, size, both = legacy(root, c, p, bp, arms)
                info.update(
                    stage="benchmark",
                    frames=size,
                    trigger=int(bp[:size, 1].sum()),
                    bp_wrong=int((bp[:size, 0] - bp[:size, 1]).sum()),
                )
                for a, x in both.items():
                    baseline.append(record(info, a, x, dict(archive=src)))
                    if a not in ARMS:
                        for b in ARMS + ["CorePW"]:
                            if b != a:
                                pairs.append(compare(info, a, b, x[:, 0], both[b][:, 0]))
    for key, table in [
        ("configs", config),
        ("summary", summary),
        ("paired", pairs),
        ("work", work),
        ("benchmark", baseline),
        ("cases", cases),
        ("interaction", gap),
    ]:
        save(dest / (key + ".csv"), table)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    dest = args.out or args.root
    dest.mkdir(exist_ok=True, parents=True)
    stats(args.root, dest)
