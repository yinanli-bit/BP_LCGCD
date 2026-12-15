"""Pack paired observations once and rebuild publication tables from that compact record."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
from run import points

P1 = Path("results/bp_gcd_hw_phase1/surface-baseline-v1")
P2 = Path("results/bp_gcd_hw_phase2/surface-p2-v1")
STAGES = ("pilot", "screen", "tune", "ablation", "main", "holdout", "history", "gate")
KEEP = ("wrong", "used", "best", "first", "dup", "weight", "minpw")
WORK = ("probes", "violations", "dropped", "flips", "xors", "reads", "compares", "states", "pool")
NA = "NA"


def reuse(code, p, bp, data):
    # P1-R left the original posterior outcomes, trace positions and LC baselines on disk.
    d = code[1:]
    path = P1 / f"larger/surface_d{d}/p{p:02d}_T08/observations.npz"
    with np.load(path, allow_pickle=False) as arr:
        method = arr["method"]
        bp_rows = method == b"QNMS"
        assert np.array_equal(arr["wrong"][bp_rows], bp["wrong"])
        assert np.array_equal(arr["bp_iterations"][bp_rows], bp["it"])
        assert np.array_equal(1 - arr["matched"][bp_rows], bp["first"])
        for key, sym in [("Exact", b"SWT-OFF"), ("ExactPW", b"PW-OFF")]:
            m = (method == sym) & (arr["L"] == 128)
            for col in ("frame", "best", "first", "wrong"):
                assert np.array_equal(data[key][col], arr[col][m]), (code, p, key, col)
        for key, sym in [("LCOSD", b"LCOSD"), ("LCGCD", b"LC-GCD")]:
            mask = method == sym
            a = np.empty(mask.sum(), dtype=bp.dtype)
            for col in a.dtype.names:
                a[col] = key if col == "method" else -1
            for col in ("frame", "wrong", "L"):
                a[col] = arr[col][mask]
            a["used"] = arr["eval"][mask]
            data[key] = a
    # Re-evaluated P2 via its original public search. Check frame by frame.
    files = sorted((P2 / "B").glob(f"d{d}_p{p:02d}_f*.csv.gz"))
    assert files
    old = []
    for file in files:
        with gzip.open(file, "rb") as f:
            old.extend(
                tuple(map(int, (a[0], a[4], a[6], a[7])))
                for line in f
                if b",four6," in line
                for a in [line.split(b",")]
            )
    assert np.array_equal(
        old, np.column_stack([data["P2"][k] for k in ("frame", "wrong", "best", "first")])
    )
    print(code, p, "P1-R + P2 same frames PASS", flush=True)


def parse(meta, files, folder):
    code, p, n, seed, legacy = meta
    blocks = defaultdict(list)
    progress = 0
    for row in files:
        assert (code, p, n, seed, legacy, progress) == tuple(
            row[k] for k in ("code", "p", "frames", "seed", "legacy", "first")
        )
        raw = gzip.decompress((folder / row["name"]).read_bytes())
        assert hashlib.sha256(raw).hexdigest() == row["sha"] and row["status"].endswith("PASS")
        f = io.BytesIO(raw)
        names = next(f).decode().strip().split(",")
        a = np.loadtxt(
            f, delimiter=",", dtype=[(k, "S32" if k == "method" else "i4") for k in names], ndmin=1
        )
        q = a["method"] == b"QNMS"
        bp = a[q]
        assert np.array_equal(bp["frame"], np.arange(progress, progress + row["count"]))
        progress += len(bp)
        blocks["QNMS"].append(bp)
        count = bp["first"].sum()
        if count:
            for z in a[~q].reshape(count, -1).T:
                assert (z["method"] == z["method"][0]).all()
                blocks[z["method"][0].decode()].append(z.copy())
    assert progress == n
    data = {k: np.concatenate(v) for k, v in blocks.items()}
    bp = data.pop("QNMS")
    if code.startswith("u") and seed == 2026:
        reuse(code, p, bp, data)
    assert ("LCOSD" in data) == (legacy or seed == 2026)
    arr = {
        "bp_wrong": bp["wrong"].astype("u1"),
        "trigger": bp["first"].astype("u1"),
        "iterations": bp["it"].astype("u1"),
    }
    fail = arr["trigger"].astype(bool)
    arr["methods"] = np.array(list(data))
    arr["limits"] = np.array([a["L"][0] for a in data.values()], dtype="i2")
    if "Gate8" in data:
        arr["last_batch"] = np.stack([data[k]["it"] for k in ("Gate1", "Gate4", "Gate8")]).astype("u1")
        assert np.all((arr["last_batch"] >= 1) & (arr["last_batch"] <= 8))
    for method, a in data.items():
        assert np.array_equal(a["frame"], bp["frame"][fail])
        assert (a["L"] == a["L"][0]).all()
        if method not in ("LCGCD", "LCOSD", "P2", "Exact", "ExactPW", "JointORB"):
            assert np.all(a["probes"] - a["dropped"] == a["L"])
            assert np.all((a["maskX"] != 0) & (a["maskZ"] != 0))
            assert np.all(a["violations"] <= a["probes"])
    # Only the sufficient per-arm sums of internal work, not per-gate traces.
    for k in KEEP:
        arr[k] = np.stack([a[k] for a in data.values()]).astype("i2")
    for k in WORK:
        arr[k] = np.array([int(a[k].sum()) if (a[k] >= 0).all() else -1 for a in data.values()])
    return arr


def interval(e, n):
    if e == 0:
        return 0, 1 - 0.05 ** (1 / n)
    z = 1.95996398454
    ctr = (e + z * z / 2) / (n + z * z)
    delta = z * math.sqrt(e * (1 - e / n) + z * z / 4) / (n + z * z)
    return max(0.0, ctr - delta), min(1.0, ctr + delta)


def pairset(names):
    # Preserve all paired data, publish the specific contrasts used for inference.
    seen = set()
    for a in (
        "Exact",
        "ExactPW",
        "LCOSD",
        "Core",
        "CorePW",
        "D12",
        "Pick4",
        "Soft8",
        "Wide12",
        "Split",
    ):
        if a not in names:
            continue
        for b in names:
            if a == b or (b, a) in seen:
                continue
            if a == "ExactPW" and not b.endswith("PW"):
                continue
            if a == "LCOSD" and b not in (
                "CorePW",
                "CoreTie",
                "CondPW",
                "LeanPW",
                "P2",
                "LCGCD",
                "Cond",
                "Core",
                "ExactPW",
            ):
                continue
            if a in ("Pick4", "Soft8", "Wide12", "Split") and b.endswith(("Mix", "Tie", "PW")):
                continue
            if a == "Core" and b.startswith("L") and b.endswith(("Tie", "PW", "Mix")):
                continue
            if a == "CorePW" and b.startswith("L") and not b.endswith("PW"):
                continue
            if a == "D12" and b.endswith(("PW", "Mix", "Tie")):
                continue
            seen.add((a, b))
            yield a, b


def summarize(key, arr, summary, pairs):
    n = key["frames"]
    bp = arr["bp_wrong"]
    fail = arr["trigger"].astype(bool)
    it = arr["iterations"]
    assert len(bp) == n and np.all((it >= 1) & (it <= 8)) and np.all(it[fail] == 8) and bp[fail].all()
    nf = int(fail.sum())
    direct = int(bp[~fail].sum())
    info = dict(**key, bp_failed=nf, direct_wrong=direct, bp_mean=it.mean())
    labels = list(map(str, arr["methods"]))
    assert len(set(labels)) == len(labels) and nf
    arms = {}
    for i, name in enumerate(labels):
        limit = int(arr["limits"][i])
        w, u, b, f, dup, pw, correct = [arr[k][i] for k in KEEP]
        assert np.all((w == 1) | (w == 0)) and len(w) == nf
        assert np.all((u > 0) & (u <= limit)) and (
            name.startswith(("Stop", "Gate")) or (u == limit).all()
        )
        errors = int(w.sum()) + direct
        lo, hi = interval(errors, n)
        row = dict(
            **info,
            method=name,
            L=limit,
            errors=errors,
            LER=errors / n,
            lo95=lo,
            hi95=hi,
            evaluations=int(u.sum()),
            all_mean=u.sum() / n,
            conditional_mean=u.mean(),
            p50=0,
            p95=0,
            p99=0,
            maximum=u.max(),
            early=int((u < limit).sum()),
        )
        row["p50"], row["p95"], row["p99"] = np.quantile(u, [0.5, 0.95, 0.99], method="inverted_cdf")
        for k in (
            "misses",
            "hit_wrong",
            "hit_rate",
            "oracle_errors",
            "oracle_LER",
            "hit_wrong_heavier",
            "mean_pw",
            "duplicate_mean",
            "mean_best",
            "mean_first",
        ):
            row[k] = NA
        if name not in ("LCOSD", "LCGCD"):
            assert np.all((b > 0) & (b <= u) & (f >= 0) & (f <= u) & (dup < u) & (dup >= 0))
            assert (w[f == 0] == 1).all() and np.all((correct < 0) == (f == 0))
            miss = int((f == 0).sum())
            bad = (w == 1) & (f != 0)
            assert errors == direct + miss + bad.sum()
            row.update(
                misses=miss,
                hit_wrong=int(bad.sum()),
                hit_rate=1 - miss / nf,
                oracle_errors=direct + miss,
                oracle_LER=(direct + miss) / n,
                hit_wrong_heavier=int((bad & (correct > pw)).sum()),
                mean_pw=pw.mean(),
                duplicate_mean=dup.mean(),
                mean_best=b.mean(),
                mean_first=f[f > 0].mean() if (f > 0).any() else NA,
            )
        for k in WORK:
            value = arr[k][i]
            ok = value >= 0
            if name in ("LCOSD", "LCGCD"):
                ok &= k in ("states", "pool", "probes")
            elif name in ("Exact", "ExactPW", "JointORB"):
                ok &= k in ("probes", "flips", "xors")
            elif name == "P2":
                ok = False
            else:
                ok &= k not in ("states", "pool")
            row[k + "_mean"] = value / nf if ok else NA
        arms[name] = w
        summary.append(row)
    row = dict.fromkeys(summary[-1], NA)
    row.update(
        **info, method="QNMS", L=0, errors=int(bp.sum()), LER=bp.mean(), evaluations=0, all_mean=0
    )
    row["lo95"], row["hi95"] = interval(int(bp.sum()), n)
    summary.append(row)
    for a, b in pairset(labels):
        x, y = arms[a], arms[b]
        saved = int(((x == 1) & (y == 0)).sum())
        added = int(((x == 0) & (y == 1)).sum())
        assert added - saved == int(y.sum()) - int(x.sum())
        delta = (added - saved) / n
        h = (
            1.96 * math.sqrt(((added + saved) / n - delta**2) / (n - 1))
            if added + saved >= 30
            else None
        )
        pairs.append(
            dict(
                **key,
                A=a,
                B=b,
                saved=saved,
                added=added,
                delta=delta,
                lo95=NA if h is None else delta - h,
                hi95=NA if h is None else delta + h,
            )
        )
    if "Gate8" in labels:
        for j, k in enumerate(("Gate1", "Gate4", "Gate8")):
            i = labels.index(k)
            assert np.all(arr["used"][i] <= 16 * arr["last_batch"][j])
            for field in ("wrong", "weight"):
                assert np.array_equal(arr[field][i], arr[field][labels.index("CorePW")])
    for label in ("Stop2", "Stop6"):
        if label in labels:
            i, j = labels.index(label), labels.index("CorePW")
            for k in ("probes", "xors", "flips", "reads", "compares"):
                assert arr[k][i] == arr[k][j]
            expected = arr["best"][j] <= arr["used"][i]
            for k in ("wrong", "best", "weight"):
                assert (arr[k][i][expected] == arr[k][j][expected]).all()
            assert (
                arr["first"][i] == np.where(arr["first"][j] <= arr["used"][i], arr["first"][j], 0)
            ).all()


def write(path, rows, check):
    tmp = io.StringIO()
    writer = csv.DictWriter(tmp, list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    if check:
        assert path.read_bytes() == tmp.getvalue().encode(), path
    else:
        with path.open("x") as out:
            out.write(tmp.getvalue())


def run(root, stage, pack=False, check=False):
    out = root / stage
    if not check:
        out.mkdir()
    jobs = defaultdict(list)
    for row in map(json.loads, (root / f"{stage}.jsonl").read_text().splitlines()):
        assert row["stage"] == stage
        jobs[row["code"], row["p"]].append(row)
    summary, pairs = [], []
    for meta in points(stage):
        c, p, n, seed, _ = meta
        path = out / f"{c}_p{p:02d}.npz"
        rows = jobs.pop((c, p))
        assert sum(r["count"] for r in rows) == n
        if pack:
            arr = parse(meta, rows, root / "local" / stage)
            if check:
                with np.load(path, allow_pickle=False) as old:
                    assert set(arr) == set(old) and all(
                        np.array_equal(old[k], v) for k, v in arr.items()
                    )
            else:
                with path.open("xb") as fp:
                    np.savez_compressed(fp, **arr)
        else:
            with np.load(path, allow_pickle=False) as x:
                arr = dict(x)
        summarize({"code": c, "p": p / 100, "seed": seed, "frames": n}, arr, summary, pairs)
        print(stage, c, p, n, len(arr["methods"]), "PASS", flush=True)
    assert not jobs
    write(out / "summary.csv", summary, check)
    write(out / "paired.csv", pairs, check)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("stages", nargs="+", choices=STAGES)
    p.add_argument("--pack", action="store_true")
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    for stage in args.stages:
        run(args.root, stage, args.pack, args.check)
