"""Audit the Git-sized archive without the local CSV. Optional P2G binary check."""

import argparse
import hashlib
import json
from tempfile import TemporaryDirectory
from pathlib import Path
import subprocess
import numpy as np

from matrices import prepare
from pack import STAGES, read, names, plans
from run import BUILD, ROOT, points, ARMS
from summary import stats, P2G
from resources import run as resources


def historical(build):
    for stage in ("main", "pilot", "holdout"):
        for d in map(json.loads, (P2G / (stage + ".jsonl")).read_text().splitlines()):
            c = d["code"]
            if c not in ("u9", "gross", "r9") or d["first"] or d["p"] != 10:
                continue
            cmd = [
                build / "css_sim",
                build / c / "hx.txt",
                build / c / "hz.txt",
                0.1,
                d["first"],
                d["count"],
                d["seed"],
                stage,
                int(c.startswith("u")),
                int(d["legacy"]),
            ]
            x = subprocess.run(list(map(str, cmd)), check=True, capture_output=True)
            assert hashlib.sha256(x.stdout).hexdigest() == d["sha"]
            print(stage, c, d["count"], "P2G bit-exact CSV PASS", flush=True)


def verify(root, build):
    ns = nt = nj = nc = 0
    for s in STAGES:
        manifest = list(map(json.loads, (root / (s + ".jsonl")).read_text().splitlines()))
        cfg = plans(s)
        jobs = 0
        for c, p, n, seed, legacy in points(s):
            bp, arms, work, tails = read(root, s, c, p)
            assert list(arms) == (ARMS if legacy else []) + names(s)
            assert bp.shape == (n, 3) and (bp[:, 1] <= bp[:, 0]).all()
            assert np.all((bp[:, 2] <= 8) & (bp[:, 2] >= 1)) and np.all(bp[bp[:, 1] == 1, 2] == 8)
            entries = [d for d in manifest if (d["code"], d["p"]) == (c, p)]
            offset = 0
            for d in entries:
                assert (d["first"], d["seed"], d["frames"], d["legacy"]) == (offset, seed, n, legacy)
                assert len(bytes.fromhex(d["sha"])) == 32 and 0 < d["count"] <= 1000
                offset += d["count"]
                jobs += 1
            assert offset == n
            f = int(bp[:, 1].sum())
            for i, (method, x) in enumerate(arms.items()):
                assert x.shape == (f, 7)
                v = cfg.get(method)
                L = v["L"] if v else 128
                wrong, used, best, first, dup, pw, correct = x.T
                assert np.all((wrong == 1) | (wrong == 0)) and np.all((used <= L) & (used > 0))
                assert (L - used).sum() == work[i, 13]
                if method in ("LCOSD", "LCGCD"):
                    assert (x[:, 2:] == -1).all()
                    continue
                assert np.all(
                    (best > 0) & (best <= used) & (first >= 0) & (first <= used) & (dup >= 0) & (dup < used)
                )
                assert (wrong[first == 0] == 1).all() and np.all((first == 0) == (correct < 0))
                if method != "Exact":
                    assert (pw[first > 0] <= correct[first > 0]).all() and (
                        pw[wrong == 0] == correct[wrong == 0]
                    ).all()
                if v:
                    count = f * v["A"] * 2
                    assert work[i, 0] == count * v["U"] and work[i, 6] == count * 32 * (v["mode"] == 1)
                    if v["groups"] * 2 * v["A"] == L:
                        assert work[i, 3] == count * (v["U"] - v["groups"])
                if method == "CorePW":
                    assert work[i, 0] == 4096 * f
            assert (np.diff(tails, axis=-1) >= 0).all()
            ns += n
            nt += f
            nc += 1
        assert len(manifest) == jobs
        nj += jobs
        print(s, jobs, "shards PASS")
    print(nc, "points", nj, "shards", ns, "BP trials", nt, "triggers including repeated samples")
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        cert = prepare(folder, True)
        assert cert == json.loads((root / "codes.json").read_text())
        for c, item in cert.items():
            for name in ("hx.txt", "hz.txt"):
                assert hashlib.sha256((build / c / name).read_bytes()).hexdigest() == item[name]
        stats(root, folder)
        resources(build, folder)
        assert {f.name for f in root.glob("*.csv")} == {f.name for f in folder.glob("*.csv")}
        for f in sorted(folder.glob("*.csv")):
            assert (root / f.name).read_bytes() == f.read_bytes()
            print(f.name, "recomputed PASS")
    figs = root / "figures"
    assert len(list(figs.glob("*.png"))) == len(list(figs.glob("*.pdf"))) == 10
    for f in figs.glob("*.png"):
        assert f.with_suffix(".pdf").read_bytes().startswith(b"%PDF")
        assert int.from_bytes(f.read_bytes()[16:20], "big") >= 3000
    print("10 PNG / PDF pairs PASS")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=ROOT)
    ap.add_argument("--build", type=Path, default=BUILD)
    ap.add_argument("--history", action="store_true")
    args = ap.parse_args()
    verify(args.root, args.build)
    if args.history:
        historical(args.build)
