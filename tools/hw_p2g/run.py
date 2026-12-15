"""Run fixed-size paired shards. Raw frame logs are local; publish compact arrays separately."""

import argparse
import concurrent.futures
import gzip
import hashlib
import json
import subprocess
from pathlib import Path

from codes import CODES, prepare


def points(stage):
    if stage == "history":
        return [(c, 10, 4000, 5106, False) for c in ("u9", "r9", "gross")]
    if stage == "gate":
        return [(c, 10, 12000, 5105, False) for c in CODES]
    if stage == "screen":
        return [(c, 10, 4000, 5102, False) for c in ("u9", "r9", "gross")]
    if stage == "tune":
        return [(c, 10, 4000, 5103, False) for c in ("u9", "r9", "gross")]
    if stage == "ablation":
        return [(c, 10, 10000, 5104, False) for c in ("u9", "r9", "gross")]
    if stage == "main":
        return [
            (c, p, 20000 if c.startswith("u") else 12000, 2026, not c.startswith("u"))
            for p in (10, 7, 5)
            for c in CODES
        ]
    if stage == "holdout":
        return [(c, 10, 12000, 5105, True) for c in CODES]
    if stage == "pilot":
        return [(c, 10, 1500, 5101, True) for c in ("u9", "r9", "gross")]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(root, build, stage, jobs, shard):
    spec = points(stage)
    if not spec:
        raise ValueError(stage)
    folder = root / "local" / stage
    folder.mkdir(parents=True, exist_ok=False)
    binary = build / "css_sim"
    binary_hash = sha(binary)
    prepare(build)
    queue = []
    for c, p, n, seed, legacy in spec:
        for first in range(0, n, shard):
            queue.append((c, p, n, first, min(shard, n - first), seed, legacy))

    def simulate(point):
        c, p, n, first, count, seed, legacy = point
        name = f"{c}_{p:02d}_{first:05d}.csv.gz"
        cmd = [
            binary,
            build / c / "hx.txt",
            build / c / "hz.txt",
            p / 100,
            first,
            count,
            seed,
            stage,
            int(c.startswith("u")),
            int(legacy),
        ]
        res = subprocess.run(list(map(str, cmd)), capture_output=True, check=False)
        log = res.stderr.decode().strip()
        print(name, res.returncode, log, flush=True)
        res.check_returncode()
        with (folder / name).open("xb") as fp:
            fp.write(gzip.compress(res.stdout, compresslevel=2, mtime=0))
        return {
            "stage": stage,
            "code": c,
            "p": p,
            "frames": n,
            "first": first,
            "count": count,
            "seed": seed,
            "legacy": legacy,
            "name": name,
            "binary": binary_hash,
            "sha": hashlib.sha256(res.stdout).hexdigest(),
            "status": log,
        }

    with concurrent.futures.ThreadPoolExecutor(jobs) as pool, (root / f"{stage}.jsonl").open("x") as f:
        for row in pool.map(simulate, queue):
            print(json.dumps(row), file=f, flush=True)
    assert binary_hash == sha(binary)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("build", type=Path)
    p.add_argument("stage")
    p.add_argument("--jobs", type=int, default=10)
    p.add_argument("--shard", type=int, default=1000)
    a = p.parse_args()
    run(**vars(a))
