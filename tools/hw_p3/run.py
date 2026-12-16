"""Paired HW-P3 frame batches. Publish manifests and compact observations only."""

import argparse
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib
import subprocess
import json
import gzip
import numpy as np
from matrices import ALL

HERE = Path(__file__).resolve().parent
ROOT = Path("results/bp_gcd_hw_phase3/general-v1")
BUILD = Path("build/p3")
ARMS = ["Exact", "ExactPW", "LCGCD", "LCOSD"]


def width(c):
    return 448 if c == "u15" else (320 if c in ("u13", "u11", "r15") else 192)


def plan(stage):
    return HERE / "plans" / (stage + ".txt")


def names(stage):
    return ["CorePW"] + [l.split()[0] for l in plan(stage).read_text().splitlines() if l.strip()]


def points(stage):
    focus = ("u9", "u11", "u13", "r9", "r11", "r13", "gross")
    if stage == "ablate":
        return [(c, 10, 12000, 6301, False) for c in ("u9", "r13", "u13", "gross")]
    if stage == "main":
        return [
            (
                c,
                p,
                20000 if c in ("u5", "u7", "u9") else 10000 if c in ("u11", "u13") else 12000,
                2026,
                False,
            )
            for p in (10, 7, 5, 12)
            for c in (ALL if p == 10 else focus)
        ]
    if stage == "holdout":
        return [(c, 10, 20000 if c in focus or c.endswith("15") else 10000, 6501, False) for c in ALL]
    if stage == "select":
        return [(c, 10, 5000, 6202, False) for c in ("gross", "u13", "r13", "u9")]
    if stage == "iterate":
        return [(c, 10, 6000, 6203, False) for c in ("gross", "u13", "r13", "u9")]
    if stage == "refine":
        return [(c, 10, 8000, 6204, False) for c in ("gross", "u15", "r13", "u9")]
    if stage == "choose":
        return [(c, 10, 10000, 6205, False) for c in ("gross", "u13", "r13", "u9")]
    if stage == "paper":
        return [(c, 10, 8000, 6302, False) for c in ("u13", "r13", "gross")]
    if stage == "cost":
        return [(c, 10, 16000, 6502, False) for c in ("u9", "r9", "u13", "r13", "u15", "gross")]
    if stage == "pilot":
        return [(c, 10, 3000, 6201, False) for c in ("gross", "u9", "r13", "u13")]
    if stage == "reference":
        return [(c, 10, 5000, 2026, True) for c in ("r11", "r13", "r15", "u15")]
    raise ValueError(stage)


def execute(build, path, stage, c, p, seed, first, count, legacy):
    binary = build / f"multi_sim_{width(c)}"
    cmd = [
        binary,
        build / c / "hx.txt",
        build / c / "hz.txt",
        p / 100,
        first,
        count,
        seed,
        path,
        int(legacy),
    ]
    res = subprocess.run(list(map(str, cmd)), capture_output=True)
    if res.returncode:
        raise RuntimeError((cmd, res.stderr))
    return res


def run(root, build, stage, jobs, shard, replay):
    dest = root / "local" / stage
    index = root / (stage + ".jsonl")
    if not replay:
        dest.mkdir(parents=True, exist_ok=False)
    expected = {} if not replay else {d["name"]: d for d in map(json.loads, index.read_text().splitlines())}
    queue = [
        (c, p, n, seed, legacy, start, min(n - start, shard))
        for c, p, n, seed, legacy in points(stage)
        for start in range(0, n, shard)
    ]

    def simulate(t):
        c, p, n, seed, legacy, first, count = t
        name = f"{c}_{p:02d}_{first:05d}.gz"
        res = execute(build, plan(stage), stage, c, p, seed, first, count, legacy)
        sha = hashlib.sha256(res.stdout).hexdigest()
        if replay:
            assert expected[name]["sha"] == sha
        else:
            with open(dest / name, "xb") as f:
                f.write(gzip.compress(res.stdout, compresslevel=1, mtime=0))
        print(stage, name, sha[:10], res.stderr.decode().strip(), flush=True)
        return dict(
            code=c, p=p, frames=n, seed=seed, legacy=legacy, first=first, count=count, name=name, sha=sha
        )

    with ThreadPoolExecutor(jobs) as pool:
        rows = list(pool.map(simulate, queue))
    if replay:
        assert list(expected.values()) == rows
    else:
        with open(index, "x") as f:
            for row in rows:
                print(json.dumps(row), file=f)


def read_raw(path):
    with gzip.open(path, "rb") as f:
        return np.fromstring(f.read().replace(b"\n", b","), dtype=np.int32, sep=",").reshape(-1, 31)


def preview(root, stage):
    for c, p, n, seed, legacy in points(stage):
        paths = sorted((root / "local" / stage).glob(f"{c}_{p:02d}_*.gz"))
        if not paths:
            continue
        mat = np.concatenate([read_raw(path) for path in paths])
        bp = mat[mat[:, 1] == 0]
        direct = int((bp[:, 2] - bp[:, 3]).sum())
        trials = mat[mat[:, 1] != 0].reshape(int(bp[:, 3].sum()), -1, 31)
        print(c, p, len(bp), "bp", direct, "triggers", len(trials))
        for a in trials.transpose(1, 0, 2):
            m = a[0, 1]
            name = names(stage)[m - 1] if m > 0 else ARMS[-m - 1]
            print(
                name,
                direct + a[:, 2].sum(),
                (a[:, 5] == 0).sum(),
                round(a[:, 6].mean(), 1),
                round(a[:, 17].mean()),
            )


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument("stage")
    arg.add_argument("--build", type=Path, default=BUILD)
    arg.add_argument("--root", type=Path, default=ROOT)
    arg.add_argument("-j", type=int, default=12)
    arg.add_argument("--replay", action="store_true")
    arg.add_argument("--preview", action="store_true")
    a = arg.parse_args()
    if a.preview:
        preview(a.root, a.stage)
    else:
        run(a.root, a.build, a.stage, a.j, 1000, a.replay)
