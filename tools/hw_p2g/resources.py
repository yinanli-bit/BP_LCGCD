"""Transparent dense-storage and folded top-k model, not post-synthesis results."""

import argparse
import json
from math import ceil
from pathlib import Path

import numpy as np
from summarize import write


def lg(n):
    return (int(n) - 1).bit_length()


def depth(n):
    v = lg(n)
    return v * (v + 1) // 2


def swaps(n):
    return (1 << lg(n)) * depth(n) // 2


def run(root, check):
    matrices = json.loads((root / "codes.json").read_text())
    output = []
    gates = []
    for c, v in matrices.items():
        n = v["n"]
        m = v["checks"] // 2
        r = v["rank_x"]
        k = n - r
        assert r == v["rank_z"]
        for name, M, A, d, U, rounds in [
            ("Split", 1, 1, 0, 64, 1),
            ("LeanPW", 16, 4, 0, 16, 1),
            ("D0", 16, 8, 0, 256, 1),
            ("D4", 16, 8, 4, 256, 1),
            ("D8", 16, 8, 8, 256, 1),
            ("CorePW", 16, 8, 12, 256, 1),
            ("CondPW", 16, 8, 12, 256, 2),
            ("Gate8", 16, 8, 12, 256, 1),
        ]:
            quota = 128 // (rounds * 2 * A)
            short = U > quota
            for engines, batch in [(1, 16), (4, 16), (8, 256)]:
                eng = min(engines, A)
                waves = ceil(A / eng)
                p = min(U, batch)
                # Folded networks retain quota items each round, the unrolled
                # case sorts U items in one pass. Full sort used as a ceiling.
                inputs = U if p == U else p + quota
                local_swaps = swaps(inputs) if short else 0
                sel = 1 + lg(k) + depth(M) if M > 1 else 0
                route = lg(M) if M > 1 else 0
                rank = max(lg(m + k), depth(k), depth(r) if d else 0)
                projection = (1 + lg(5) + lg(d + 4) + depth(inputs)) if short else 0
                # All quota outputs per engine can be expanded in parallel.
                expansion = lg(5) + 1 + lg(n)
                side = (
                    sel + waves * (route + rank + ceil(U / p) * projection + expansion) + lg(A * quota)
                )
                front = rounds * side + (rounds - 1) * 2
                for W in (4, 16):
                    # Score all 128 in batches. No overlap assumed for Gate8.
                    score = 1 + lg(n) + lg(W) + 1
                    if name == "Gate8":
                        score = lg(ceil(n / 8)) + 8 * (
                            1 + lg(8) + 1 + 1 + lg(n) + lg(W) + 1 + ceil(16 / W) - 1
                        )
                    else:
                        score += ceil(128 / W) - 1
                    output.append(
                        {
                            "code": c,
                            "method": name,
                            "n": n,
                            "k_logical": v["k"],
                            "rate": v["k"] / n,
                            "r_axis": r,
                            "stored": M,
                            "active_axis": A,
                            "rounds": rounds,
                            "quota": quota,
                            "probes": 2 * U * A * rounds,
                            "delta": d,
                            "LC_state_path_cells": 0,
                            "LC_signatures": 2**d,
                            "LC_project_bits": 13 * d * 2 * eng,
                            "T_P_bits": 2 * M * r * (m + k),
                            "map_bits": 2 * M * n * lg(n),
                            "dependent_check_bits": 2 * m * (m - r),
                            "pattern_bits": 12 * U,
                            "component_buffer_bits": 128 * n,
                            "basis_engines_axis": eng,
                            "mask_lanes_engine": p if short else 0,
                            "full_score_lanes": W,
                            "basis_selection_CE": 2 * swaps(M),
                            "column_sort_CE": 2 * eng * (swaps(k) + (swaps(r) if d else 0)),
                            "local_sort_CE": 2 * eng * local_swaps,
                            "local_batches": rounds * waves * ceil(U / p) if short else 0,
                            "front_stages": front,
                            "scoring_stages": score,
                            "estimated_total_stages": front + score,
                        }
                    )
        with (
            np.load(root / "gate" / f"{c}_p10.npz") as g,
            np.load(root / "holdout" / f"{c}_p10.npz") as full,
        ):
            a = list(g["methods"]).index("CorePW")
            b = list(full["methods"]).index("CorePW")
            for field in ("trigger", "iterations", "bp_wrong"):
                assert np.array_equal(g[field], full[field])
            for field in ("wrong", "used", "best", "first", "dup", "weight", "minpw"):
                assert np.array_equal(g[field][a], full[field][b])
            for i, last in enumerate(g["last_batch"]):
                k0 = list(g["methods"]).index(f"Gate{[1, 4, 8][i]}")
                evaluated = g["used"][k0]
                gates.append(
                    {
                        "code": c,
                        "blocks": [1, 4, 8][i],
                        "triggers": len(last),
                        "mean_eval": evaluated.mean(),
                        "mean_last_batch": last.mean(),
                        "last_batch_8": int((last == 8).sum()),
                        "p99_last_batch": np.quantile(last, 0.99, method="inverted_cdf"),
                        "max_last_batch": last.max(),
                        "identical_labels": int((g["wrong"][a] == g["wrong"][k0]).sum()),
                    }
                )
    write(root / "hardware.csv", output, check)
    write(root / "gate_batches.csv", gates, check)
    print(
        "PASS",
        len(output),
        "hardware scenarios, gate/holdout agreement on",
        sum(r["triggers"] for r in gates[::3]),
        "postprocess frames",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("--check", action="store_true")
    run(**vars(p.parse_args()))
