"""Independent consistency audit of the Surface P2 archive and report inputs."""

import argparse
from collections import Counter
import csv
from pathlib import Path
import tempfile
from replay import GROUPS, jobs
from resources import build
from run import digest, plan
from summarize import write, read
from PIL import Image
import numpy as np


def rows(src):
    with src.open() as stream:
        return list(csv.DictReader(stream))


def verify(root, create):
    index = []
    for path, d, p, start, n, seed, group in jobs(root):
        index.append(
            dict(
                group=group,
                d=d,
                p=p,
                Tmax=8,
                alpha=0.625,
                seed=seed,
                start=start,
                frames=n,
                path=path.relative_to(root).as_posix(),
                sha256=digest(path),
            )
        )
    if create:
        write(root / "archive.csv", index)
    with tempfile.TemporaryDirectory() as tmp:
        build(Path(tmp))
        write(Path(tmp) / "archive.csv", index)
        for f in Path(tmp).iterdir():
            assert f.read_bytes() == (root / f.name).read_bytes()
    print("PASS storage, matrices, archive index", len(index), "raw files")
    aggregate = Counter()
    for group in GROUPS:
        by_key = {}
        config = Counter()
        for a in rows(root / group / "summary.csv"):
            d, p, l, n = int(a["d"]), float(a["p"]), int(a["L"]), int(a["frames"])
            name = a["method"]
            key = (d, p, name, l)
            assert key not in by_key
            by_key[key] = a
            config[d, p] += 1
            assert float(a["LER"]) == int(a["errors"]) / n
            if a["misses"] != "NA":
                assert int(a["misses"]) + int(a["direct_wrong"]) + int(a["hit_wrong"]) == int(
                    a["errors"]
                )
                assert int(a["hit_wrong"]) == sum(
                    int(a["hit_wrong_" + k]) for k in ["lighter", "heavier", "tie"]
                )
                assert int(a["p50"]) <= int(a["p95"]) <= int(a["p99"]) <= int(a["maximum"]) <= l
                if name in (
                    "four0",
                    "four4",
                    "four6",
                    "four8",
                    "cover6",
                    "early6",
                    "cover",
                ) or name.endswith("_four"):
                    assert int(a["misses"]) == 0 and float(a["avg_classes"]) == 4
                if name != "early6":
                    assert int(a["early"]) == 0
                else:
                    assert int(a["evaluations"]) == 128 * int(a["bp_failed"]) - 124 * int(a["early"])
            if name == "QNMS":
                aggregate[group, "calls"] += n
                aggregate[group, "failed"] += int(a["bp_failed"])
                assert int(a["errors"]) == int(a["direct_wrong"]) + int(a["bp_failed"])
        for d, percent, n, seed, stage, legacy in plan(group):
            p = percent / 100
            q = by_key[d, p, "QNMS", 0]
            assert int(q["frames"]) == n and int(q["seed"]) == seed
            frames = 0
            for job in index:
                if (job["group"], job["d"], job["p"]) == (group, d, p):
                    assert job["start"] == frames and job["seed"] == seed
                    frames += job["frames"]
            assert frames == n
        pairs = set()
        for r in rows(root / group / "paired.csv"):
            d, p, n = int(r["d"]), float(r["p"]), int(r["frames"])
            keys = [(d, p, r[x], int(r["L_" + x])) for x in ("A", "B")]
            a, b = [by_key[key] for key in keys]
            pair = frozenset(keys)
            assert pair not in pairs and len(pair) == 2
            pairs.add(pair)
            oo, of, fo, ff = [int(r[k]) for k in ("both_ok", "added", "saved", "both_fail")]
            assert (
                oo + of + fo + ff == n and fo + ff == int(a["errors"]) and of + ff == int(b["errors"])
            )
            if {r["A"], r["B"]} == {"cover6", "early6"}:
                assert of == fo == 0
                aggregate[group, "logical_pairs"] += int(a["bp_failed"])
        assert len(pairs) == sum(x * (x - 1) // 2 for x in config.values())
        print(
            "PASS",
            group,
            "points",
            len(config),
            "rows",
            len(by_key),
            "pairs",
            len(pairs),
            "BP",
            aggregate[group, "calls"],
            "fail",
            aggregate[group, "failed"],
            "cover6/early6 pairs",
            aggregate[group, "logical_pairs"],
        )
    for f in sorted((root / "figures").glob("*.png")):
        with Image.open(f) as im:
            assert im.width >= 4000
            im.verify()
        pdf = f.with_suffix(".pdf").read_bytes()
        assert (
            pdf.startswith(b"%PDF")
            and pdf.rstrip().endswith(b"%%EOF")
            and b"/FontFile2" in pdf
            and b"/Subtype /Image" not in pdf
        )
    assert len(list((root / "figures").glob("*.png"))) == 12
    print("PASS 12 high-resolution PNG and 12 vector PDF")
    # Trace examples selected by deterministic outcome criteria. Input labels
    # used only after all algorithms have produced their decisions.
    db = read(sorted((root / "A").glob("d9_p10*.csv.gz")))
    exact = db["exact_swt", 128]
    cases = []
    bad = exact["wrong"] == 1
    for label, keep in [
        ("miss", bad & (exact["first"] == 0)),
        ("heavier", bad & (exact["correct_min_pw"] > exact["win_pw"])),
        ("adverse", (~bad) & (db["ensemble", 128]["wrong"] == 1)),
    ]:
        j = int(np.flatnonzero(keep)[0])
        for a in (
            "exact_swt",
            "exact_pw",
            "center_swt",
            "centerR4_swt",
            "anchor_swt",
            "sector",
            "ensemble",
        ):
            r = db[a, 128][j]
            cases.append(
                dict(case=label, method=a, **{k: int(r[k]) for k in r.dtype.names if k != "method"})
            )
    if create:
        write(root / "case_studies.csv", cases)
    assert [{k: str(v) for k, v in r.items()} for r in cases] == rows(root / "case_studies.csv")
    print("PASS deterministic case selection and paired outcomes")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument(
        "--create", action="store_true", help="write the archive index and case studies once"
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("assertions required")
    verify(args.run, args.create)
