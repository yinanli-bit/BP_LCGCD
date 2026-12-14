"""Validate the Surface Code archives using only the published counters, pairs and histograms."""
from collections import Counter, defaultdict
import csv
import itertools
import json
from pathlib import Path
import sys

from run_hw_p1 import METHODS, SEEDS, points, subset


def table(path):
    with path.open() as f:
        yield from csv.DictReader(f)


def key(r):
    return r["code"],r["p"],r["Tmax"],r["method"],r["L"]


def check_exact(r, nf, events, hist):
    name = r["method"]
    assert int(r["resource"]) == int(r["fallback"]) == 0
    assert sum(int(r[k]) for k in ("budget","strict","dai","exhausted")) == nf
    assert int(r["errors"]) == int(r["oracle_errors"]) + int(r["list_hit_but_output_wrong"])
    assert int(r["oracle_errors"]) == int(r["direct_wrong"])+int(r["misses"])
    assert float(r["oracle_LER"]) == int(r["oracle_errors"])/int(r["frames"])
    assert int(r["pop"]) == int(r["evaluations"]) <= nf * int(r["L"])
    assert int(r["push"]) >= int(r["pop"]) and int(r["peek"]) == int(r["strict_tests"])
    label = ("PW","SWT","strict","DAI")[METHODS.index(name)]
    relevant = [e for e in events if e["L"] == r["L"]]
    assert sum(int(e["count"]) for e in relevant)==nf
    for suffix,column in [("_wrong","post_errors"),("_hit","hit_frames")]:
        assert sum(int(e["count"])*int(e[label+suffix]) for e in relevant) == int(r[column])
    if name=="SWT-TRIVIAL":
        assert int(r["changed_vs_swt_off"]) == 0
    if name=="SWT-DAI":
        assert sum(int(e["count"]) for e in relevant if e["dai_only"]=="1")==int(r["dai"])
        assert sum(int(e["count"]) for e in relevant if e["SWT_hit"]=="1" and
                   e["DAI_hit"]=="0")==int(r["lost_hits_vs_off"])
    for field in ("best","updates","first","eval"):
        counts = hist[key(r),field]
        assert sum(counts.values()) == nf
        if field=="first":
            assert counts["miss"] == int(r["misses"])
        if field=="eval":
            assert sum(int(k)*v for k,v in counts.items()) == int(r["evaluations"])
            ordered = sorted(int(x) for x in counts.elements())
            for q in [50,95,99]:
                assert r[f"p{q}"] == (str(ordered[(q*nf-1)//100]) if nf else "NA")


def verify(root,group):
    meta = list(map(json.loads,(root/"manifest.jsonl").read_text().splitlines()))
    assert meta[0]["fixed_iterations"] is False and meta[0]["alpha"]==.625
    assert meta[0]["methods"]==METHODS
    assert meta[0]["group"]==group and meta[0]["seed"]==SEEDS[group]
    plans = [p for p in meta if p["type"]=="point"]
    assert [(p["phase"],p["code"],round(100*p["p"]),p["Tmax"],p["frames"],p["limits"],p["legacy"])
            for p in plans]==list(points(group))
    dims = {p["code"]:(p["n"],p["rank"],p["Kb"]) for p in meta if p["type"]=="matrix"}
    assert set(dims)=={p["code"] for p in plans}
    summary = list(table(root/"summary.csv"))
    summaries = {key(r):r for r in summary}
    assert len(summaries)==len(summary)
    planned = {(p["code"],str(p["p"]),str(p["Tmax"])) for p in plans}
    for filename in ("posterior_tail","common_failures"):
        rows = list(table(root/(filename+".csv")))
        if filename=="posterior_tail":
            assert {(r["code"],r["p"],r["Tmax"]) for r in rows}==planned
            assert len(rows)==len(planned)
        else:
            exact = {k for k in summaries if k[3] in METHODS}
            assert set(map(key,rows))==exact and len(rows)==len(exact)
    hist = defaultdict(Counter)
    for row in table(root/"search_histograms.csv"):
        assert key(row) in summaries and row["method"] in METHODS
        hist[key(row),row["metric"]][row["value"]] += int(row["count"])
    totals = Counter()
    seen=set()
    for p in plans:
        assert p["returncode"]==0 and p["seed"]==SEEDS[group]
        assert p["origin"] in ("simulation","reuse")
        assert p["command"][3:]==list(map(str,[p["p"],p["frames"],p["Tmax"],p["seed"],int(p["legacy"]),*p["limits"]]))
        folder=root/p["path"]
        assert (folder/"observations.npz").is_file()
        log = (folder/"check.log").read_text().splitlines()
        actual = {k:int(v) for k,v in (entry.split("=") for entry in log[-1].split())}
        n,nf = p["frames"],actual["failed"]
        d=int(p["code"].split("_d")[1])
        physical=d*d+(d-1)**2
        assert tuple(actual[k] for k in ("n","rank","Kb"))==dims[p["code"]]==(physical,physical-1,physical+1)
        assert actual["bp_calls"]==n and actual["strict_pairs"]==nf*len(p["limits"])
        assert actual["strict_pairs"]*4==actual["exact_calls"]
        assert actual["resource"]==actual["strict_mismatches"]==actual["prefix_mismatches"]==0
        totals.update({k:v for k,v in actual.items() if k not in ("n","rows","rank","Kb")})
        totals[p["origin"]+"_frames"]+=n
        events=list(table(folder/"outcomes.csv")) if nf else []
        scored=0
        expected={("QNMS",0)}|set(itertools.product(METHODS,p["limits"]))
        if p["legacy"]:
            expected.update({("LCOSD",128),("LC-GCD",128)})
        for r in table(folder/"result.csv"):
            name=r["method"]
            expected.remove((name,int(r["L"])))
            assert r==summaries[key(r)] and key(r) not in seen
            seen.add(key(r))
            assert (r["code"],float(r["p"]),int(r["Tmax"]),int(r["frames"]))==(p["code"],p["p"],p["Tmax"],n)
            assert float(r["LER"])==int(r["errors"])/n and int(r["bp_failed"])==nf
            assert int(r["evaluations"])/n==float(r["all_mean"])
            if name not in METHODS:
                continue
            check_exact(r,nf,events,hist)
            scored+=int(r["evaluations"])
            totals["strict_stops" if name=="SWT-TRIVIAL" else "other_strict"]+=int(r["strict"])
            totals["dai_only"]+=int(r["dai"])
        assert not expected and scored==actual["verified_candidates"]
    assert len(seen)==len(summary)
    # All same-budget switches, same-method budget switches, QNMS contrasts
    # and same-configuration comparisons across BP caps must be present once.
    expected_pairs=set()
    by_sample=defaultdict(list)
    for code,p,t,name,l in summaries:
        by_sample[code,p].append((t,name,l))
    for sample,configs in by_sample.items():
        for a,b in itertools.combinations(configs,2):
            if ((a[0]==b[0] and (a[1]==b[1] or a[2]==b[2] or "0" in (a[2],b[2])))
                    or a[1:]==b[1:]):
                expected_pairs.add((sample,frozenset((a,b))))
    pairs=0
    for r in table(root/"paired_comparison.csv"):
        a,b=[summaries[r["code"],r["p"],r["T_"+x],r[x],r["L_"+x]] for x in "AB"]
        expected_pairs.remove(((r["code"],r["p"]),frozenset((key(a)[2:],key(b)[2:]))))
        oo,of,fo,ff=[int(r[k]) for k in ("both_ok","A_ok_B_fail","A_fail_B_ok","both_fail")]
        assert oo+of+fo+ff==int(r["n"])==int(a["frames"])==int(b["frames"])
        assert fo+ff==int(a["errors"]) and of+ff==int(b["errors"])
        assert float(r["delta_B_minus_A"])==(of-fo)/int(r["n"])
        if r["A"]=="SWT-OFF" and r["B"]=="SWT-TRIVIAL":
            assert of==fo==0 and int(b["evaluations"])<=int(a["evaluations"])
        pairs+=1
    assert not expected_pairs
    print(f"PASS {group} points={len(plans)} summaries={len(seen)} paired_tables={pairs}")
    print(dict(totals))
    return totals


if __name__=="__main__":
    if not __debug__:
        sys.exit("do not disable checks")
    base=Path(sys.argv[1])
    totals={group:verify(subset(base,group),group) for group in SEEDS}
    print("Performance only (excluding validation)",dict(totals["main"]+totals["confirmation"]+totals["budget_check"]))
