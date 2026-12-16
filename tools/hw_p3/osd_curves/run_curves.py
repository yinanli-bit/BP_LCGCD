"""Pair the P3 floating sweep with the existing dynamic LCOSD and qOSD orders."""

import argparse
import gzip
import json
import hashlib
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from run import BUILD, ROOT, points
from pack import read
from summary import P2, P2G

FOCUS = ("u9", "u11", "u13", "r9", "r11", "r13", "gross")
PROB = (5, 7, 10, 12)
OUT = ROOT / "osd_curves"
METHODS = {"CorePW": 128, "C64": 128, "B128": 128, "qOSD0": 1, "qOSD7": 128, "qOSD10": 1024, "LCOSD": 128}


def design():
    for c, p, n, seed, _ in points("main"):
        if c in ("u15", "r15"):
            n = 5000
        if p == 12:
            old, src = 0, "new"
        elif c in ("u11", "u13"):
            old, src = n, ("P2-A" if p == 10 else "P2-B")
        elif c in ("r11", "r13", "r15", "u15"):
            old, src = (5000, "P3-reference") if p == 10 else (0, "new")
        else:
            old, src = n, "P2G-main"
        yield c, p, n, seed, old, src


def simulate(path, build, jobs):
    path.mkdir(exist_ok=False, parents=True)

    def one(args):
        c, p, n, seed, old, src, f = args
        k = min(1000, n - f)
        name = f"{c}_p{p:02d}_{f:05d}.csv.gz"
        cmd = [
            build / "p3_osd_reference",
            build / c / "hx.txt",
            build / c / "hz.txt",
            p / 100,
            f,
            k,
            seed,
            old,
        ]
        res = subprocess.run(list(map(str, cmd)), capture_output=True)
        if res.returncode:
            raise RuntimeError((cmd, res.stderr))
        with (path / name).open("xb") as h:
            h.write(gzip.compress(res.stdout, mtime=0))
        print(name, res.stderr.decode().strip(), flush=True)
        return dict(
            code=c,
            p=p,
            seed=seed,
            start=f,
            count=k,
            source=src,
            first_new=old,
            name=name,
            sha256=hashlib.sha256(res.stdout).hexdigest(),
        )

    tasks = [(*point, j) for point in design() for j in range(0, point[2], 1000)]
    tasks.sort(key=lambda t: (t[-1] < t[4], -t[1], -int(t[0][1:] if t[0] != "gross" else 10)))
    with ThreadPoolExecutor(jobs) as pool:
        manifest = list(pool.map(one, tasks))
    with (path / "manifest.jsonl").open("x") as h:
        for d in manifest:
            print(json.dumps(d), file=h)


def raw_lcosd(c, p, bp, src):
    if src.startswith("P2-"):
        q = []
        lc = []
        for f in sorted((P2 / src[-1]).glob(f"d{c[1:]}_p{p:02d}_f*.csv.gz")):
            with gzip.open(f, "rt") as z:
                for line in z:
                    v = line.split(",", 6)
                    if v[1] == "QNMS":
                        q.append([int(v[i]) for i in [0, 4, 3]])
                    if v[1] == "LCOSD" and v[2] == "128":
                        assert v[5] == "128"
                        lc.append((int(v[0]), int(v[4])))
        q = np.array(q)
        lc = np.array(lc)
        assert np.array_equal(q[:, 0], np.arange(len(bp))) and np.array_equal(q[:, 1:], bp[:, [0, 2]])
        assert np.array_equal(lc[:, 0], np.flatnonzero(bp[:, 1]))
        return lc[:, 1]
    if src == "P3-reference":
        prev, arms, _, _ = read(ROOT, "reference", c, p)
        assert np.array_equal(prev, bp)
        return arms["LCOSD"][:, 0]
    if src == "P2G-main":
        with np.load(P2G / "main" / f"{c}_p{p:02d}.npz") as prev:
            assert np.array_equal(
                np.stack([prev[k] for k in ["bp_wrong", "trigger", "iterations"]], axis=1), bp
            )
            row = list(prev["methods"]).index("LCOSD")
            assert (prev["used"][row] == 128).all()
            return prev["wrong"][row]
    assert src == "new" and not len(bp)
    return np.array([], int)


def pack(path, out):
    records = list(map(json.loads, (path / "manifest.jsonl").read_text().splitlines()))
    for c, p, n, seed, old, src in design():
        bp = read(ROOT, "main", c, p)[0][:n]
        batches = []
        for d in sorted((d for d in records if d["code"] == c and d["p"] == p), key=lambda d: d["start"]):
            assert (d["first_new"], d["source"], d["seed"]) == (old, src, seed)
            raw = gzip.decompress((path / d["name"]).read_bytes())
            assert hashlib.sha256(raw).hexdigest() == d["sha256"]
            batches.append(
                np.fromstring(raw.replace(b"\n", b","), sep=",", dtype=int).reshape(d["count"], 8)
            )
        full = np.concatenate(batches)
        assert np.array_equal(full[:, 0], np.arange(n)) and np.array_equal(full[:, 1:4], bp)
        trig = bp[:, 1].astype(bool)
        assert (full[~trig, 4:] == bp[~trig, :1]).all()
        assert np.array_equal(full[:, 7] == -1, trig & (np.arange(n) < old))
        full[full[:, 7] == -1, 7] = raw_lcosd(c, p, bp[:old], src)
        assert np.isin(full[:, 4:], [0, 1]).all()
        with (out / "frames" / f"{c}_p{p:02d}.npz").open("xb") as h:
            np.savez_compressed(h, wrong=full[trig, 4:].astype("u1"))
        print(c, p, n, int(trig.sum()), src, old, "PASS", flush=True)
    with (out / "manifest.jsonl").open("xb") as h:
        h.write((path / "manifest.jsonl").read_bytes())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("action", choices=["run", "pack"])
    ap.add_argument("--build", type=Path, default=BUILD)
    ap.add_argument("--raw", type=Path, default=ROOT / "local" / "osd_curves")
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("-j", type=int, default=12)
    args = ap.parse_args()
    if args.action == "run":
        simulate(args.raw, args.build, args.j)
    else:
        (args.out / "frames").mkdir(exist_ok=True, parents=True)
        pack(args.raw, args.out)
