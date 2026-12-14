"""Run fixed sample groups at the repository root. Each group is write-once."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import generate_qldpc as codes


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def plan(group):
    # d, percent, frames, seed, experiment, run legacy decoders
    if group in ("pilot", "screen"):
        for d in [5, 9, 11, 13] if group == "pilot" else [5, 7, 9, 11, 13]:
            yield (
                d,
                10,
                1500 if group == "pilot" else 3000,
                3401 if group == "pilot" else 3402,
                group,
                False,
            )
    elif group == "B":
        for p in (7, 5, 3, 10):
            for d in (13, 11, 9, 7, 5):
                yield d, p, 10000 if d > 9 else 20000, 2026, "B", d > 9 and p != 10
    elif group == "validation":
        for d in (13, 11, 9, 7, 5):
            yield d, 10, 10000 if d > 9 else 20000, 4501, "validation", True
        yield 9, 7, 20000, 4501, "validation", True
    elif group == "C":
        for d in (13, 11, 9, 7, 5):
            yield d, 10, 20000 if d == 9 else 10000, 4502, "C", False
    elif group == "tune":
        for d in (13, 9, 7, 5):
            yield d, 10, 4000, 3403, "tune", False
    elif group == "A":
        for d in (13, 11, 9, 7, 5):
            yield d, 10, 20000 if d <= 9 else 10000, 2026, "A", d > 9
        yield 9, 5, 20000, 2026, "A", False
    else:
        raise ValueError(group)


def run(args):
    root = args.run / args.group
    binary = args.build / "surface_sim"
    points = list(plan(args.group))
    root.mkdir(parents=True, exist_ok=False)
    matrices = {}
    jobs = []
    for d, p, n, seed, stage, legacy in points:
        directory = args.build / f"surface_d{d}"
        if d not in matrices:
            hx, hz = codes.surface_code(d)
            ranks = codes.verify(directory.name, hx, hz)
            codes.save_stabilizers(directory, hx, hz)
            matrices[d] = dict(
                n=hx.cols,
                rank=sum(ranks),
                free=2 * hx.cols - sum(ranks),
                files={m.name: digest(m) for m in directory.glob("h?.txt")},
            )
        for start in range(0, n, 2500 if legacy else 5000):
            size = min(n - start, 2500 if legacy else 5000)
            name = f"d{d}_p{p:02}_f{start:05}"
            command = list(
                map(
                    str,
                    [
                        binary,
                        directory / "hx.txt",
                        directory / "hz.txt",
                        p / 100,
                        start,
                        size,
                        seed,
                        stage,
                        int(legacy),
                    ],
                )
            )
            jobs.append(
                dict(
                    d=d,
                    p=p / 100,
                    seed=seed,
                    start=start,
                    frames=size,
                    legacy=legacy,
                    name=name,
                    command=command,
                )
            )
    header = dict(
        group=args.group,
        matrices=matrices,
        binary_sha256=digest(binary),
        alpha=0.625,
        Tmax=8,
        fixed_iterations=False,
        noise="uniform depolarizing code capacity",
        revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
    )

    def execute(job):
        path = root / (job["name"] + ".csv.gz")
        with path.open("xb") as f, (root / (job["name"] + ".log")).open("x") as log:
            with gzip.GzipFile(filename="", fileobj=f, mode="wb", compresslevel=1, mtime=0) as out:
                with subprocess.Popen(job["command"], stdout=subprocess.PIPE, stderr=log) as proc:
                    shutil.copyfileobj(proc.stdout, out)
                    status = proc.wait()
        print(job["name"], "exit", status, flush=True)
        if status:
            raise RuntimeError(job)
        return dict(job, sha256=digest(path))

    with (root / "manifest.jsonl").open("x") as f, ThreadPoolExecutor(args.jobs) as pool:
        print(json.dumps(header), file=f, flush=True)
        for item in pool.map(execute, jobs):
            print(json.dumps(item), file=f, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run", type=Path)
    p.add_argument("group")
    p.add_argument("--build", type=Path, default=Path("build/p2"))
    p.add_argument("--jobs", type=int, default=10)
    run(p.parse_args())
