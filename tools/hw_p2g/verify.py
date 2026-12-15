"""Verify the Git-sized bundle without staging files or requiring local CSV logs."""

import argparse
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import codes
import numpy as np
import resources
import summarize
from PIL import Image


def cases(root):
    for code in ["u9", "r9", "gross"]:
        with np.load(root / "main" / f"{code}_p10.npz") as samples:
            labels = list(samples["methods"])

            def v(m, k="wrong", labels=labels, samples=samples):
                return samples[k][labels.index(m)]

            frames = np.flatnonzero(samples["trigger"])
            rules = {
                "coverage_rescue": (v("ExactPW", "first") == 0) & (v("CorePW") == 0),
                "representative_rescue": (v("ExactPW", "first") > 0)
                & (v("ExactPW", "minpw") > v("ExactPW", "weight"))
                & (v("CorePW") == 0),
                "regression": (v("ExactPW") == 0) & (v("CorePW") == 1),
                "still_missing": (v("CorePW", "first") == 0) & (v("LCOSD") == 0),
                "conditional_rescue": (v("CorePW") == 1) & (v("CondPW") == 0),
            }
            for rule, mask in rules.items():
                if not mask.any():
                    continue
                i = np.flatnonzero(mask)[0]
                for m in ["ExactPW", "LeanPW", "CorePW", "CondPW", "LCOSD"]:
                    row = {
                        "code": code,
                        "p": 0.1,
                        "seed": 2026,
                        "rule": rule,
                        "frame": int(frames[i]),
                        "method": m,
                    }
                    row.update({k: int(v(m, k)[i]) for k in summarize.KEEP})
                    yield row


def verify(root, create):
    with TemporaryDirectory() as tmp:
        assert codes.prepare(Path(tmp), True) == json.loads((root / "codes.json").read_text())
    total = points = records = 0
    for stage in summarize.STAGES:
        summarize.run(root, stage, check=True)
        with (root / stage / "summary.csv").open() as f:
            data = list(csv.DictReader(f))
        db = {(r["code"], r["p"], r["method"]): int(r["errors"]) for r in data}
        with (root / stage / "paired.csv").open() as f:
            for r in csv.DictReader(f):
                key = (r["code"], r["p"])
                assert db[key + (r["B"],)] - db[key + (r["A"],)] == int(r["added"]) - int(r["saved"])
                assert (
                    abs(float(r["delta"]) * int(r["frames"]) - int(r["added"]) + int(r["saved"])) < 1e-8
                )
        for r in data:
            if r["method"] == "QNMS":
                total += int(r["frames"])
                points += 1
        records += len((root / f"{stage}.jsonl").read_text().splitlines())
    resources.run(root, True)
    summarize.write(root / "cases.csv", list(cases(root)), not create)
    figs = root / "figures"
    png = list(figs.glob("*.png"))
    assert len(png) == len(list(figs.glob("*.pdf"))) == 11
    for f in png:
        with Image.open(f) as im:
            assert im.size[0] >= 4000
            im.verify()
        pdf = f.with_suffix(".pdf").read_bytes()
        assert pdf.startswith(b"%PDF") and b"/Font" in pdf
    print("PASS", len(png), "PNG/PDF pairs, matrices, paired marginals, raw cases")
    print("PASS", points, "points", records, "shards", total, "BP calls including same-frame replays")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("--create", action="store_true")
    verify(**vars(p.parse_args()))
