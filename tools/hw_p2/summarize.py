"""Rebuild or byte-check all statistics from integer frame observations."""

import argparse
import csv
import gzip
import itertools
import json
import math
from collections import defaultdict
from pathlib import Path
import tempfile
import numpy as np
from run import digest, plan

P1 = Path("results/bp_gcd_hw_phase1/surface-baseline-v1")
NA = "NA"


def write(path, rows):
    with path.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def ci(errors, n):
    if not errors:
        return 0, 1 - 0.05 ** (1 / n)
    z = 1.959963984540054
    center = (errors + z * z / 2) / (n + z * z)
    radius = z * math.sqrt(errors * (1 - errors / n) + z * z / 4) / (n + z * z)
    return center - radius, min(1, center + radius)


def avg(x):
    return round(float(np.mean(x)), 8) if len(x) else NA


def inputs(root, group):
    db = defaultdict(list)
    if (root / "manifest.jsonl").exists():
        header, *jobs = map(json.loads, (root / "manifest.jsonl").read_text().splitlines())
        assert header["group"] == group and header["fixed_iterations"] is False
        assert header["alpha"] == 0.625 and header["Tmax"] == 8
        for x in jobs:
            path = root / (x["name"] + ".csv.gz")
            assert x["sha256"] == digest(path)
            assert "status=PASS" in path.with_suffix("").with_suffix(".log").read_text()
            db[x["d"], x["p"], x["seed"]].append(path)
    else:
        assert group in ("pilot", "screen")
        for d, p, n, seed, _, _ in plan(group):
            db[d, p / 100, seed].append(root / f"d{d}.csv.gz")
    assert {f for fs in db.values() for f in fs} == set(root.glob("*.csv.gz"))
    return db


def read(files):
    blocks = defaultdict(list)
    for f in files:
        with gzip.open(f, "rt") as stream:
            names = next(stream).strip().split(",")
            data = np.loadtxt(
                stream,
                delimiter=",",
                dtype=[(k, "S36" if k == "method" else "i4") for k in names],
                ndmin=1,
            )
        # Every failed BP frame has the same set of arms, successes have none.
        bp = data["method"] == b"QNMS"
        blocks["QNMS", 0].append(data[bp])
        count = int((data["residual"][bp] == 1).sum())
        if not count:
            continue
        rest = data[~bp].reshape(count, -1)
        seen = set()
        for a in rest.T:
            key = a["method"][0].decode(), int(a["L"][0])
            assert (
                (a["method"] == a["method"][0]).all() and (a["L"] == key[1]).all() and key not in seen
            )
            seen.add(key)
            blocks[key].append(a.copy())
    return {k: np.concatenate(v) for k, v in blocks.items()}


def check_p1(d, p, db, bp):
    path = P1 / f"larger/surface_d{d}/p{round(100 * p):02}_T08/observations.npz"
    with np.load(path, allow_pickle=False) as x:
        method = x["method"]
        q = method == b"QNMS"
        n = len(bp)
        for column, target in [("wrong", "wrong"), ("it", "bp_iterations")]:
            assert np.array_equal(bp[column], x[target][q][:n])
        assert np.array_equal(bp["residual"], 1 - x["matched"][q][:n])
        for (name, l), a in list(db.items()):
            if name not in ("exact_swt", "exact_pw"):
                continue
            sel = (
                (method == (b"SWT-OFF" if name == "exact_swt" else b"PW-OFF"))
                & (x["L"] == l)
                & (x["frame"] < n)
            )
            for k in ["frame", "wrong", "best", "first"]:
                assert np.array_equal(a[k], x[k][sel]), (d, p, k)
        for name, original in [("LCOSD", b"LCOSD"), ("LCGCD", b"LC-GCD")]:
            sel = (method == original) & (x["frame"] < n)
            a = np.empty(sel.sum(), dtype=bp.dtype)
            for k in a.dtype.names:
                a[k] = name if k == "method" else -1
            for k in ("frame", "wrong", "L"):
                a[k] = x[k][sel]
            a["used"] = x["eval"][sel]
            db[name, 128] = a
    print("P1 paired replay PASS", d, p, n, flush=True)


def point(meta, db, out):
    n = meta["frames"]
    bp = db["QNMS", 0]
    assert np.array_equal(bp["frame"], np.arange(n))
    fail = bp["residual"] == 1
    nf = int(fail.sum())
    assert nf > 0 and (bp["it"][fail] == 8).all() and (bp["wrong"][fail] == 1).all()
    assert ((bp["it"] >= 1) & (bp["it"] <= 8)).all()
    direct = int(bp["wrong"][~fail].sum())
    if meta["seed"] == 2026 and meta["d"] <= 9:
        check_p1(meta["d"], meta["p"], db, bp)
    arms = {}
    for (name, l), a in db.items():
        wrong = bp["wrong"].copy()
        if l:
            assert np.array_equal(a["frame"], np.flatnonzero(fail))
            wrong[fail] = a["wrong"]
        arms[name, l] = wrong
        errors = int(wrong.sum())
        lo, hi = ci(errors, n)
        idx = dict(meta, method=name, L=l)
        used = a["used"] if l else np.zeros(0, dtype=int)
        q = np.quantile(used, [0.50, 0.95, 0.99, 1], method="inverted_cdf").tolist() if l else [NA] * 4
        row = dict(
            idx,
            errors=errors,
            LER=errors / n,
            lo95=lo,
            hi95=hi,
            bp_failed=nf,
            direct_wrong=direct,
            bp_fail_rate=nf / n,
            bp_mean=avg(bp["it"]),
            evaluations=int(used.sum()),
            all_mean=used.sum() / n,
            conditional_mean=avg(used),
            p50=q[0],
            p95=q[1],
            p99=q[2],
            maximum=q[3],
        )
        columns = "misses hit_wrong hit_rate oracle_errors oracle_LER oracle_lo95 oracle_hi95 best_mean first_mean retention overlap_rate mean_flips mean_xors inversions residual avg_classes win_pw true_pw hit_wrong_heavier hit_wrong_tie hit_wrong_lighter early".split()
        row.update(dict.fromkeys(columns, NA))
        if name not in ("QNMS", "LCGCD", "LCOSD"):
            assert ((a["best"] > 0) & (a["best"] <= used) & (used <= l) & (a["first"] <= used)).all()
            hit = a["first"] > 0
            bad = hit & (a["wrong"] == 1)
            assert (a["wrong"][~hit] == 1).all()
            misses = int((~hit).sum())
            oracle = direct + misses
            assert oracle + int(bad.sum()) == errors
            assert (a["overlap"] <= used).all()
            if name == "exact_swt":
                assert (a["keep"] == 1).all() and (a["overlap"] == l).all()
            diff = a["correct_min_pw"][bad] - a["win_pw"][bad]
            olo, ohi = ci(oracle, n)
            row.update(
                misses=misses,
                hit_wrong=int(bad.sum()),
                hit_rate=avg(hit),
                oracle_errors=oracle,
                oracle_LER=oracle / n,
                oracle_lo95=olo,
                oracle_hi95=ohi,
                best_mean=avg(a["best"]),
                first_mean=avg(a["first"][hit]),
                retention=avg(a["keep"]),
                overlap_rate=avg(a["overlap"] / used),
                mean_flips=a["flips"].sum() / used.sum(),
                mean_xors=a["xors"].sum() / used.sum(),
                inversions=int(a["inversions"].sum()),
                residual=avg(a["residual"]),
                avg_classes=avg(a["classes"]),
                win_pw=avg(a["win_pw"]),
                true_pw=avg(a["true_pw"]),
                hit_wrong_heavier=int((diff > 0).sum()),
                hit_wrong_tie=int((diff == 0).sum()),
                hit_wrong_lighter=int((diff < 0).sum()),
                early=int((used < l).sum()),
            )
            for k in ("used", "best", "first", "win_flips", "basis"):
                bins = np.bincount(a[k])
                for v in np.flatnonzero(bins):
                    out["histograms"].append(
                        dict(
                            idx,
                            metric=k,
                            value="miss" if not v and k == "first" else int(v),
                            count=int(bins[v]),
                        )
                    )
        out["summary"].append(row)
    for (a, l), (b, m) in itertools.combinations(arms, 2):
        x, y = arms[a, l], arms[b, m]
        oo, of, fo, ff = map(int, np.bincount(2 * x + y, minlength=4))
        assert oo + of + fo + ff == n
        delta = (of - fo) / n
        radius = 1.96 * math.sqrt(max(0, ((of + fo) / n - delta**2) / (n - 1)))
        out["paired"].append(
            dict(
                meta,
                A=a,
                L_A=l,
                B=b,
                L_B=m,
                both_ok=oo,
                added=of,
                saved=fo,
                both_fail=ff,
                delta=delta,
                lo95=delta - radius if of + fo >= 30 else NA,
                hi95=delta + radius if of + fo >= 30 else NA,
            )
        )


def aggregate(source, group, dest):
    files = inputs(source, group)
    out = defaultdict(list)
    for d, p, n, seed, _, _ in plan(group):
        data = read(files.pop((d, p / 100, seed)))
        if group == "B" and d > 9 and p == 10:
            original = read(sorted((source.parent / "A").glob(f"d{d}_p10_*.csv.gz")))
            assert np.array_equal(original["QNMS", 0], data["QNMS", 0])
            for key in ("LCGCD", "LCOSD"):
                data[key, 128] = original[key, 128]
            print("A same-frame LC replay PASS", d, p, n)
        point(dict(d=d, p=p / 100, seed=seed, frames=n), data, out)
    assert not files
    for name, rows in out.items():
        write(dest / (name + ".csv"), rows)
        print(group, name, len(rows), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("groups", nargs="+")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("validation requires assertions")
    for group in args.groups:
        src = args.run / group
        if args.check:
            with tempfile.TemporaryDirectory() as temp:
                folder = Path(temp)
                aggregate(src, group, folder)
                for path in folder.glob("*.csv"):
                    assert path.read_bytes() == (src / path.name).read_bytes()
                print(group, "PASS identical CSVs", flush=True)
        else:
            aggregate(src, group, src)
