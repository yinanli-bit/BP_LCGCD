"""Smoke gate. Recheck frame identities, prefixes and accounting before scaling up."""
import csv
import itertools
import json
from pathlib import Path
import sys


def check(run, raw):
    points = [json.loads(s) for s in (run/"manifest.jsonl").read_text().splitlines()]
    smoke = [p for p in points if p.get("phase") == "smoke"]
    assert len(smoke) == 6 and all(p["returncode"] == 0 for p in smoke)
    evidence = []
    for point in smoke:
        failed = calls = count = 0
        with (raw/point["path"]/"frames.csv").open() as f:
            for frame, rows in itertools.groupby(csv.DictReader(f), key=lambda r: int(r["frame"])):
                assert frame == count
                count += 1
                bp = next(rows)
                assert bp["method"] == "QNMS" and 1 <= int(bp["bp_iterations"]) <= point["Tmax"]
                if int(bp["matched"]):
                    assert not list(rows)
                    continue
                failed += 1
                assert int(bp["wrong"]) == 1 and int(bp["bp_iterations"]) == point["Tmax"]
                arms = {(int(r["L"]), r["method"]): r for r in rows}
                assert len(arms) == 4*len(point["limits"])
                calls += len(arms)
                for limit in point["limits"]:
                    pw, off, strict, dai = [arms[limit, name] for name in points[0]["methods"]]
                    for r in (pw, off, strict, dai):
                        assert 1 <= int(r["best"]) <= int(r["eval"]) == int(r["pop"]) <= limit
                        assert int(r["push"]) >= int(r["pop"]) and not int(r["fallback"])
                        assert int(r["wrong"]) or int(r["first"])
                        assert (int(r["eval"]) == limit) == (r["reason"] == "budget")
                        assert int(r["first"]) <= int(r["eval"])
                    assert int(pw["eval"]) == int(off["eval"]) == limit and pw["first"] == off["first"]
                    assert strict["wrong"] == off["wrong"] and not int(strict["changed"])
                    assert strict["best"] == off["best"] and int(dai["eval"]) <= int(strict["eval"])
        assert count == point["frames"] and 0 < failed < count
        evidence.append(f'{point["path"]}: PASS frames={count} BP_failed={failed} exact_calls={calls}')
    text = "\n".join(evidence)+"\n"
    print(text, end="")
    with (run/"evidence/smoke.ok").open("x") as log:
        log.write(text)


if __name__ == "__main__":
    check(*map(Path, sys.argv[1:]))
