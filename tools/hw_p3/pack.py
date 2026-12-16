"""Frame outcomes and sufficient operational counters. No physical labels in the decoder."""

import argparse
import hashlib
import gzip
import json
from pathlib import Path
import numpy as np
from run import points, names, ARMS, ROOT, plan

STAGES = "pilot select iterate refine choose paper ablate reference main holdout cost".split()
METRICS = "wrong used best first dup weight minpw".split()
COUNTERS = "probes nonzero kept_nonzero local_cmp rank_cmp base_cmp head_cmp flips xors reads shared rows columns skipped head projection added active_bits aux1 aux2".split()
TAILS = "xors compare reads".split()
PARAM = "design M A U delta L rule mode touch cross gate groups feedback bias steer".split()


def plans(stage):
    return {
        r[0]: dict(zip(PARAM, map(int, r[1:]), strict=True))
        for r in (s.split() for s in plan(stage).read_text().splitlines())
    }


def point_path(root, stage, c, p):
    return root / stage / f"{c}_p{p:02d}.npz"


def matrix(root, stage, c, p, n, legacy):
    file = root / (stage + ".jsonl")
    ids = ([-1, -2, -3, -4] if legacy else []) + list(range(1, len(names(stage)) + 1))
    arms = (ARMS if legacy else []) + names(stage)
    assert len(set(arms)) == len(arms)
    pieces = []
    batches = []
    offset = 0
    config = plans(stage)
    for info in map(json.loads, file.read_text().splitlines()):
        if (info["code"], info["p"]) != (c, p):
            continue
        raw = gzip.decompress((root / "local" / stage / info["name"]).read_bytes())
        assert hashlib.sha256(raw).hexdigest() == info["sha"]
        mat = np.fromstring(raw.replace(b"\n", b","), dtype=np.int32, sep=",").reshape(-1, 31)
        bp = mat[mat[:, 1] == 0]
        assert info["first"] == offset and np.array_equal(
            bp[:, 0], np.arange(offset, offset + info["count"])
        )
        assert (bp[:, 3] <= bp[:, 2]).all() and np.all((1 <= bp[:, 4]) & (bp[:, 4] <= 8))
        hits = bp[bp[:, 3] == 1]
        assert (hits[:, 4] == 8).all()
        block = mat[mat[:, 1] != 0].reshape(len(hits), len(ids), 31)
        assert (block[:, :, 1] == ids).all() and (block[:, :, 0] == hits[:, :1]).all()
        batches.append(bp[:, 2:5])
        pieces.append(block[:, :, 2:29])
        offset += len(bp)
    assert offset == n
    bp = np.concatenate(batches)
    observations = np.concatenate(pieces).transpose(1, 0, 2)
    totals = []
    stats = []
    for name, arm in zip(arms, observations, strict=True):
        w, used, best, first, dup, weight, minpw = arm[:, :7].T
        work = dict(zip(COUNTERS, arm[:, 7:].T, strict=True))
        budget = config[name]["L"] if name in config else 128
        assert np.all((w == 0) | (w == 1)) and (used + work["skipped"] == budget).all()
        if name not in ["LCOSD", "LCGCD"]:
            assert (best > 0).all() and (best <= used).all() and (first <= used).all()
            assert np.all((first == 0) == (minpw < 0)) and (w[first == 0] == 1).all() and (dup < used).all()
            if name != "Exact":
                assert np.all(weight[first > 0] <= minpw[first > 0])
        if name in config:
            r = config[name]
            count = 2 * r["A"]
            assert (work["probes"] == count * r["U"]).all()
            assert (work["head_cmp"] == count * 32 * (r["mode"] == 1)).all()
            assert (work["kept_nonzero"] <= budget).all()
            if r["groups"] * count == budget:
                assert (work["local_cmp"] == count * (r["U"] - r["groups"])).all()
        elif name == "CorePW":
            assert (work["probes"] == 4096).all()
        totals.append(arm[:, 7:].sum(axis=0))
        compare = (
            work["aux1"]
            if name == "CorePW"
            else sum(work[k] for k in ("rank_cmp", "head_cmp", "base_cmp", "local_cmp"))
        )
        reads = work["aux2"] if name == "CorePW" else work["reads"] + work["shared"]
        stats.append(
            [np.percentile(v, [50, 95, 99, 100], method="higher") for v in (work["xors"], compare, reads)]
        )
    data = observations[:, :, :7]
    assert data.min() >= -1 and data.max() < 255
    return dict(
        bp=bp.astype("u1"),
        methods=np.array(arms),
        observations=np.where(data < 0, 255, data).astype("u1"),
        work=np.array(totals),
        tails=np.array(stats),
    )


def read(root, stage, c, p):
    with np.load(point_path(root, stage, c, p)) as z:
        data = z["observations"].astype("i2")
        data[data == 255] = -1
        return z["bp"], dict(zip(z["methods"].tolist(), data)), z["work"], z["tails"]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=ROOT)
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--only", choices=STAGES)
    a = ap.parse_args()
    for stage in [a.only] if a.only else STAGES:
        for c, p, n, seed, legacy in points(stage):
            result = matrix(a.root, stage, c, p, n, legacy)
            path = point_path(a.root, stage, c, p)
            if a.verify:
                with np.load(path) as z:
                    assert all(np.array_equal(v, z[k]) for k, v in result.items())
            else:
                path.parent.mkdir(exist_ok=True)
                with path.open("xb") as f:
                    np.savez_compressed(f, **result)
            print(stage, c, p, n, len(result["methods"]), "PASS", flush=True)
