"""Re-run every nonlegacy arm in a fresh build. Compare raw CSV bytes in frame order."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
import subprocess
import tempfile
from run import Path, plan, codes, digest

GROUPS = ("pilot", "screen", "A", "tune", "B", "validation", "C")


def jobs(root):
    for group in GROUPS:
        base = root / group
        if (base / "manifest.jsonl").exists():
            header, *items = map(json.loads, (base / "manifest.jsonl").read_text().splitlines())
            for job in items:
                yield (
                    base / (job["name"] + ".csv.gz"),
                    job["d"],
                    job["p"],
                    job["start"],
                    job["frames"],
                    job["seed"],
                    group,
                )
        else:
            assert group in ("pilot", "screen")
            for d, p, n, seed, _, _ in plan(group):
                yield (base / f"d{d}.csv.gz", d, p / 100, 0, n, seed, group)


def check(root, exe, workers, legacy):
    with tempfile.TemporaryDirectory() as tmp:
        for name, d in codes.SURFACE_CODES.items():
            hx, hz = codes.build_code(name)
            codes.verify(name, hx, hz)
            codes.save_stabilizers(Path(tmp) / str(d), hx, hz)

        def one(item):
            path, d, p, start, n, seed, group = item
            directory = Path(tmp) / str(d)
            old = (
                (group == "A" and d > 9)
                or (group == "B" and d > 9 and p != 0.10)
                or group == "validation"
            )
            cmd = [
                exe,
                directory / "hx.txt",
                directory / "hz.txt",
                str(p),
                str(start),
                str(n),
                str(seed),
                group,
                str(int(legacy and old)),
            ]
            with gzip.open(path, "rb") as ref, subprocess.Popen(cmd, stdout=subprocess.PIPE) as proc:
                for i, row in enumerate(ref):
                    if not legacy and (b",LCGCD," in row or b",LCOSD," in row):
                        continue
                    line = proc.stdout.readline()
                    if line != row:
                        proc.kill()
                        raise ValueError((path, i, line, row))
                assert not proc.stdout.read() and proc.wait() == 0
            print("PASS", path, flush=True)
            return n

        print("executable", exe, digest(exe), "include_legacy", legacy, flush=True)
        with ThreadPoolExecutor(workers) as pool:
            counts = list(pool.map(one, jobs(root)))
        print("PASS raw CSV replay", len(counts), "shards", sum(counts), "BP calls")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run", type=Path)
    p.add_argument("exe", type=Path)
    p.add_argument("--jobs", type=int, default=8)
    p.add_argument("--legacy", action="store_true")
    if not __debug__:
        p.error("assertions required")
    args = p.parse_args()
    check(args.run, args.exe, args.jobs, args.legacy)
