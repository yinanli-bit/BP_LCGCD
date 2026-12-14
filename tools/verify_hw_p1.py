"""Validate archived P1 evidence without simulation traces. Run with Python 3."""
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import sys

root = Path(sys.argv[1])
arms = ("PW-OFF", "SWT-OFF", "SWT-TRIVIAL", "SWT-DAI")


def table(path):
    with (root/path).open() as f:
        yield from csv.DictReader(f)


def key(r):
    return r["code"],r["p"],r["Tmax"],r["method"],r["L"]


summaries = {key(r):r for r in table("summary.csv")}
points = [p for p in map(json.loads, (root/"manifest.jsonl").read_text().splitlines()) if p["type"]=="point"]
expected = (8,72) if root.name == "confirmation" else (34,594)
assert (len(points),len(summaries)) == expected
hist = defaultdict(Counter)
for row in table("search_histograms.csv"):
    hist[key(row),row["metric"]][row["value"]] += int(row["count"])
totals = Counter()
for p in points:
    assert p["returncode"] == 0
    d = Path(p["path"])
    log = (root/d/"check.log").read_text().splitlines()
    actual = {k:int(v) for k,v in (entry.split("=") for entry in log[-1].split())}
    n = p["frames"]
    assert actual["bp_calls"] == n
    assert actual["failed"] * len(p["limits"]) == actual["strict_pairs"]
    assert actual["strict_pairs"]*4 == actual["exact_calls"]
    assert actual["resource"] == actual["strict_mismatches"] == actual["prefix_mismatches"] == 0
    totals.update({k:v for k,v in actual.items() if k not in ("n","rows","rank","Kb")})
    events = list(table(d/"outcomes.csv")) if actual["failed"] else []
    scored = 0
    for r in table(d/"result.csv"):
        name = r["method"]
        assert r == summaries[key(r)]
        assert float(r["LER"]) == int(r["errors"])/n and int(r["bp_failed"]) == actual["failed"]
        if name not in arms:
            continue
        scored += int(r["evaluations"])
        nf = actual["failed"]
        assert int(r["resource"]) == int(r["fallback"]) == 0
        assert sum(int(r[k]) for k in ("budget","strict","dai","exhausted")) == nf
        assert int(r["errors"]) == int(r["direct_wrong"]) + int(r["misses"]) + int(r["list_hit_but_output_wrong"])
        assert int(r["pop"]) == int(r["evaluations"]) <= nf * int(r["L"])
        label = ("PW", "SWT", "strict", "DAI")[arms.index(name)]
        relevant = [e for e in events if e["L"] == r["L"]]
        for suffix,column in [("_wrong","post_errors"), ("_hit","hit_frames")]:
            assert sum(int(e["count"])*int(e[label+suffix]) for e in relevant) == int(r[column])
        if name=="SWT-TRIVIAL":
            assert int(r["changed_vs_swt_off"]) == 0
        for field in ("best","updates","first","eval"):
            counts = hist[key(r),field]
            assert sum(counts.values()) == nf
            if field=="first":
                assert counts["miss"] == int(r["misses"])
            if field=="eval":
                assert sum(int(k)*v for k,v in counts.items()) == int(r["evaluations"])
        totals["strict_stops" if name=="SWT-TRIVIAL" else "other_strict"]+=int(r["strict"])
        totals["dai_only"]+=int(r["dai"])
    assert scored == actual["verified_candidates"]
pairs = 0
for r in table("paired_comparison.csv"):
    a,b = [summaries[r["code"],r["p"],r["T_"+x],r[x],r["L_"+x]] for x in "AB"]
    oo,of,fo,ff = [int(r[k]) for k in ("both_ok","A_ok_B_fail","A_fail_B_ok","both_fail")]
    assert oo+of+fo+ff == int(r["n"]) == int(a["frames"]) == int(b["frames"])
    assert fo+ff == int(a["errors"]) and of+ff == int(b["errors"])
    if r["A"]=="SWT-OFF" and r["B"]=="SWT-TRIVIAL":
        assert of==fo==0
    pairs+=1
print(f"PASS points={len(points)} summaries={len(summaries)} paired_tables={pairs}")
print(dict(totals))
