"""Audit reuse against the committed Surface Code records, not a working copy."""
import argparse
import csv
import io
import json
from pathlib import Path

from run_hw_p1 import PREVIOUS, ROOT, SEEDS, SOURCE, previous, subset


def rows(blob):
    return list(csv.DictReader(io.StringIO(blob.decode())))


def comparable(record):
    # Only the confirmation directory label was renamed. The new oracle
    # columns are derived separately and verified by verify_hw_p1.py.
    return tuple(sorted((k,v) for k,v in record.items() if k!="phase" and not k.startswith("oracle_")))


def confirm(run, group):
    directory = subset(run,group)
    info = list(map(json.loads,(directory/"manifest.jsonl").read_text().splitlines()))
    reused = [p for p in info if p.get("origin")=="reuse"]
    assert len(reused)=={"validation":6,"main":14,"confirmation":4}[group]
    source = ROOT/PREVIOUS
    if group=="confirmation":
        source /= "confirmation"
    print(group,"source:",SOURCE,source)
    old = list(map(json.loads,previous(group,"manifest.jsonl").splitlines()))
    assert old[0]["sha256"]==info[0]["sha256"]
    plans = {p["path"]:p for p in old if p["type"]=="point"}
    for p in reused:
        assert p["source_commit"]==SOURCE
        key = Path(p["source_path"])
        original = plans[str(key)]
        assert original["command"][3:]==p["command"][3:] and original["code"]==p["code"]
        dest = directory/p["path"]
        for name in ["check.log","outcomes.csv"]:
            assert (dest/name).read_bytes()==previous(group,key/name),key
        assert list(map(comparable,rows((dest/"result.csv").read_bytes()))) == list(map(
            comparable,rows(previous(group,key/"result.csv")))),key
        print("PASS",key,"->",p["path"],"n",p["frames"])
    codes = {p["code"] for p in reused}
    names = ["summary","paired_comparison","search_histograms"]
    if group!="confirmation":
        names.append("common_failures")
    if group=="main":
        names.append("posterior_tail")
    for name in names:
        def select(records):
            return sorted(comparable(r) for r in records if r["code"] in codes)
        old_rows = select(rows(previous(group,name+".csv")))
        new_rows = select(rows((directory/(name+".csv")).read_bytes()))
        assert old_rows and old_rows==new_rows,(group,name)
        print("PASS",name,len(old_rows))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    parser.add_argument("--group",choices=SEEDS,action="append")
    args=parser.parse_args()
    if not __debug__:
        parser.error("do not disable checks")
    for group in args.group or SEEDS:
        if group!="budget_check":
            confirm(args.run,group)
