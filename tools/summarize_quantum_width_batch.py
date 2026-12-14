#!/usr/bin/env python3
"""Validate completed width experiments and index their unchanged simulation CSVs."""
import csv
import argparse
import os
from pathlib import Path
import re


def read_result(path):
    lines = path.read_text().splitlines()
    metadata = {}
    for line in lines:
        if line.startswith("#"):
            metadata.update(re.findall(r"(\w+)=([^\s]+)", line))
    algorithm = dict(re.findall(r"(\w+)=([^\s]+)", next(l for l in lines if l.startswith("# experiment="))))
    rows = list(csv.DictReader(l for l in lines if not l.startswith("#")))
    return metadata, algorithm, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--check-only", action="store_true", help="validate without writing output files")
    args = parser.parse_args()
    root = args.root
    settings = dict(line.split("=", 1) for line in (root / "configuration.txt").read_text().splitlines())
    groups = list(csv.DictReader((root / "groups.csv").open()))
    assert len(groups) == 10
    steps = list(map(float, settings["deltas"].split()))
    points = list(map(float, settings["p_points"].split()))
    limit, target = int(settings["max_frames"]), int(settings["failure_target"])
    seed = settings["seed"]
    baseline = Path(settings["float"])
    _, _, float_rows = read_result(baseline)
    assert [float(r["p"]) for r in float_rows] == points
    baseline_entry = next(r for r in csv.DictReader((baseline.parent.parent / "manifest.csv").open())
                          if r["csv"] == baseline.parent.name + "/result.csv")
    baseline_entry["csv"] = os.path.relpath(baseline, root)
    index = [baseline_entry]
    output = []
    kinds = ("ch", "app", "v2c", "lambda", "c2v", "rel")
    for group in groups:
        widths = tuple(map(int, group["widths"].split()))
        entries = list(csv.DictReader((root / group["group"] / "manifest.csv").open()))
        assert [float(e["resolution"]) for e in entries] == steps, group["group"]
        for entry in entries:
            path = root / group["group"] / entry["csv"]
            meta, alg, rows = read_result(path)
            assert meta["QUANTIZATION_MODE"] == "ON" and meta["diagnostics"] == "1"
            assert tuple(map(int, meta["widths"].split(";"))) == widths
            assert float(meta["resolution"]) == float(entry["resolution"])
            assert meta["seed"] == seed and int(meta["max_frames"]) == limit
            assert int(meta["max_logical_failures"]) == target
            assert alg["algorithm"] == "BP-LCGCD" and alg["bp_iterations"] == "32"
            assert float(alg["nms_scale"]) == .625 and alg["bp_fixed_iterations"] == "false"
            assert alg["delta"] == "8" and alg["candidate_limit"] == "1024"
            assert alg["score_mode"] == "PRIOR_WEIGHT" and alg["stop_policy"] == "disabled"
            assert alg["post_policy"] == "on_failure"
            assert [float(r["p"]) for r in rows] == points
            n = int(meta["n"])
            message_bits, rel_bits = int(meta["message_bits"]), int(meta["reliability_bits"])
            E = (message_bits - 3*n*(widths[0]+widths[1])) // (3*widths[2]+widths[3]+widths[4])
            for row in rows:
                N, F, I, LC = (int(row[k]) for k in ("frames", "failures", "bp_iterations", "post_invocations"))
                assert 0 < N <= limit and 0 <= F <= min(target, N)
                assert row["experiment"] == entry["curve"]
                assert row["point_stop"] == ("failure_target" if F == target else "max_limit")
                assert F == target or N == limit
                assert float(row["ler"]) == F/N and float(row["avg_bp_iterations"]) == I/N
                assert N <= I <= 32*N
                assert int(row["bp_calls"]) == int(row["program_bp_calls"]) == N
                assert int(row["post_candidates"]) == 1024*LC
                assert int(row["phase1_failed_frames"]) == int(row["budget_stops"]) == LC
                for k in ("no_candidate_frames", "syndrome_mismatch_frames", "resource_stops",
                          "exhausted_stops", "trivial_stops", "dai_stops"):
                    assert int(row[k]) == 0, (path, k)
                counts = (3*n*N, 3*n*I, 3*E*I, E*I, E*I, 2*n*LC)
                rates = {}
                for kind, count in zip(kinds, counts):
                    assert int(row[f"quant_{kind}"]) == count
                    sat, zero = int(row[f"saturated_{kind}"]), int(row[f"zero_{kind}"])
                    assert 0 <= sat <= count and 0 <= zero <= count
                    rates[f"sat_rate_{kind}"] = sat/count if count else ""
                output.append(dict(group=group["group"], widths=entry["widths"], delta=entry["resolution"],
                                   **row, lc_rate=LC/N, message_bits=message_bits,
                                   reliability_bits=rel_bits, path_bits=int(meta["bits"]), **rates))
            index.append(dict(entry, csv=group["group"] + "/" + entry["csv"]))
    master = root / "manifest.csv"
    if master.exists():
        assert list(csv.DictReader(master.open())) == index
    elif not args.check_only:
        with master.open("x", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(index[0])); writer.writeheader(); writer.writerows(index)
    for filename, rows in (("summary.csv", output),
                           ("summary_delta_0.8.csv", [r for r in output if float(r["delta"]) == .8])):
        if args.check_only:
            continue
        with (root / filename).open("x", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(output[0])); writer.writeheader(); writer.writerows(rows)
    print(f"Validated {len(groups)} groups, {len(index)-1} curves, {len(output)} p points")
    print(f"Actual decoder frames: {sum(int(r['frames']) for r in output)}")
    print(f"Complete Pauli candidates: {sum(int(r['post_candidates']) for r in output)}")
    print(root / "summary.csv")


if __name__ == "__main__":
    main()
