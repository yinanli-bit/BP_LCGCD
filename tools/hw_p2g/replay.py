"""Replay selected (or all) raw streams, before compression, including legacy references."""

import argparse
import hashlib
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

from codes import prepare
from summarize import STAGES


def check(root, binary, stages, jobs):
    with TemporaryDirectory() as directory:
        d = Path(directory)
        assert prepare(d, True) == json.loads((root / "codes.json").read_text())

        def replay(meta):
            code = d / meta["code"]
            ar = [
                binary,
                code / "hx.txt",
                code / "hz.txt",
                meta["p"] / 100,
                meta["first"],
                meta["count"],
                meta["seed"],
                meta["stage"],
                int(meta["code"].startswith("u")),
                int(meta["legacy"]),
            ]
            r = subprocess.run(list(map(str, ar)), capture_output=True, check=True)
            return (
                r.stderr.decode().strip() == meta["status"]
                and hashlib.sha256(r.stdout).hexdigest() == meta["sha"]
            )

        count = total = 0
        with ThreadPoolExecutor(jobs) as pool:
            for stage in stages:
                work = list(map(json.loads, (root / f"{stage}.jsonl").read_text().splitlines()))
                for meta, ok in zip(work, pool.map(replay, work)):
                    if not ok:
                        raise RuntimeError(f"replay differs in {stage}/{meta['name']}")
                    total += meta["count"]
                    count += 1
                print(stage, len(work), sum(x["count"] for x in work), "PASS", flush=True)
        print("raw records including legacy:", count, "shards", total, "BP invocations PASS")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("binary", type=Path)
    p.add_argument("--stages", nargs="+", choices=STAGES, default=STAGES)
    p.add_argument("--jobs", type=int, default=10)
    check(**vars(p.parse_args()))
