"""Aggregate paired HW-P1 observations. No pooling across p, codes or Tmax."""
import csv
import itertools
import json
import math
from pathlib import Path
import sys

import numpy as np

EXACT = ("PW-OFF", "SWT-OFF", "SWT-TRIVIAL", "SWT-DAI")
NA = "NA"


def write(path, rows):
    with path.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def ci(wrong, n):
    if not wrong:
        return 0, 1-.05**(1/n), "one-sided-exact"
    z = 1.959963984540054
    center = (wrong+z*z/2)/(n+z*z)
    radius = z*math.sqrt(wrong*(1-wrong/n)+z*z/4)/(n+z*z)
    return center-radius, min(1, center+radius), "Wilson"


def avg(x):
    return round(float(np.mean(x)), 9) if len(x) else NA


def quantiles(x):
    if not len(x):
        return [NA]*4
    return np.quantile(x, [.5, .95, .99, 1], method="inverted_cdf").astype(int).tolist()


def read(path):
    with path.open() as f:
        names = f.readline().strip().split(",")
    types = [(k, "S12" if k in ("method", "reason") else "f8" if k in ("cpu_s", "logloss", "hard_error")
              else "i4") for k in names]
    return np.loadtxt(path, delimiter=",", skiprows=1, dtype=types, ndmin=1)


def summarize(info, run, raw, hist, all_obs):
    records = read(raw/info["path"]/"frames.csv")
    n, t = info["frames"], info["Tmax"]
    bp = records[records["method"] == b"QNMS"]
    fail = bp["matched"] == 0
    direct = (~fail) & (bp["wrong"] == 1)
    nf, nd = int(fail.sum()), int(direct.sum())
    assert np.array_equal(bp["frame"], np.arange(n))
    assert (bp["bp_iterations"][fail] == t).all() and (bp["wrong"][fail] == 1).all()
    key = (info["code"], info["p"])
    meta = {k: info[k] for k in ("phase", "code", "p", "Tmax")}
    methods = [("QNMS", 0)] + [(a, l) for l in info["limits"] for a in EXACT]
    if info["legacy"]:
        methods += [("LC-GCD", 128), ("LCOSD", 128)]
    assert len(records) == n + nf*(len(methods)-1)
    obs = all_obs.setdefault(key, {})
    obs[t] = dict(fail=fail, loss=bp["logloss"].copy(), hard=bp["hard_error"].copy(), arms={})
    rows, events, arms = [], [], {}
    for name, limit in methods:
        exact = name in EXACT
        post = limit != 0
        a = records[(records["method"] == name.encode()) & (records["L"] == limit)] if post else bp[:0]
        assert not post or np.array_equal(a["frame"], np.flatnonzero(fail))
        wrong = bp["wrong"].astype(bool)
        if post:
            wrong[fail] = a["wrong"]
        total = int(wrong.sum())
        lo, hi, kind = ci(total, n)
        ev = a["eval"]
        cond = quantiles(ev)
        common = dict(meta, method=name, L=limit)
        first = np.zeros(n, dtype=np.int32)
        if exact:
            assert np.all((a["best"] >= 1) & (a["best"] <= ev) & (ev <= limit) & (ev == a["pop"]))
            assert np.all((a["first"] <= ev) & ((a["first"] > 0) | (a["wrong"] == 1)))
            assert np.all((ev == limit) == (a["reason"] == b"budget"))
            first[fail] = a["first"]
            arms[name] = a
            if name == "SWT-DAI" and nf:
                # Compact joint observations. Count outcomes before converting
                # to rates, with explicit OFF and actually visited prefix hits.
                fields = {}
                for label, short in zip(EXACT, ("PW", "SWT", "strict", "DAI")):
                    fields[short+"_wrong"] = arms[label]["wrong"]
                    fields[short+"_hit"] = arms[label]["first"] > 0
                fields.update(strict_stop=arms["SWT-TRIVIAL"]["reason"]==b"strict",
                              dai_strict=a["reason"]==b"strict", dai_only=a["reason"]==b"dai",
                              dai_changed=a["changed"], dai_worse=a["worse"])
                patterns, counts = np.unique(np.column_stack(list(fields.values())), axis=0, return_counts=True)
                assert counts.sum() == nf
                for pattern,count in zip(patterns,counts):
                    events.append(dict(L=limit, **dict(zip(fields,pattern)), count=count))
            if name == "SWT-TRIVIAL":
                assert np.array_equal(wrong, obs[t]["arms"]["SWT-OFF", limit][0]) and not a["changed"].sum()
            if name == "SWT-OFF":
                assert np.array_equal(first, obs[t]["arms"]["PW-OFF", limit][1])
            for field in ("eval", "best", "updates", "first"):
                counts = np.bincount(a[field])
                for value in np.flatnonzero(counts):
                    hist.append(dict(common, metric=field, value="miss" if field=="first" and not value else value,
                                     count=counts[value]))
        obs[t]["arms"][name, limit] = wrong, first
        hit = int(np.count_nonzero(first))
        off = obs[t]["arms"].get(("SWT-OFF", limit))
        lost = int(np.count_nonzero((off[1]>0) & (first==0))) if off and exact else 0
        stops = {s:int((a["reason"]==s.encode()).sum()) for s in ("budget","exhausted","strict","dai","resource")}
        assert sum(stops.values()) == len(a)
        costs = {k:int(a[k].sum()) if exact else NA for k in ("push","pop","peek","expanded","strict_tests",
                                                              "dai_tests","dai_qubits","fallback")}
        cpu = bp["cpu_s"].sum()
        rows.append(dict(common, frames=n, errors=total, LER=total/n, lo95=lo, hi95=hi, interval=kind,
            bp_failed=nf, bp_fail_rate=nf/n, direct_wrong=nd, bp_iters=int(bp["bp_iterations"].sum()),
            mean_iters=avg(bp["bp_iterations"]), trigger_rate=len(a)/n, post_frames=len(a),
            post_errors=total-nd if post else NA, logloss_failed=avg(bp["logloss"][fail]),
            hard_error_failed=avg(bp["hard_error"][fail]), evaluations=int(ev.sum()), all_mean=ev.sum()/n,
            conditional_mean=avg(ev), p50=cond[0], p95=cond[1], p99=cond[2], maximum=cond[3],
            best_mean=avg(a["best"]) if exact else NA, updates_mean=avg(a["updates"]) if exact else NA,
            hit_frames=hit if exact else NA, hit_rate=hit/nf if exact and nf else NA, misses=nf-hit if exact else NA,
            first_hit_mean=avg(first[first>0]) if exact else NA, list_hit_but_output_wrong=total-nd-nf+hit if exact else NA,
            lost_hits_vs_off=lost if exact else NA, **stops, **costs, heap_peak=int(a["peak"].max()) if exact and nf else NA,
            changed_vs_swt_off=int(a["changed"].sum()) if name.startswith("SWT-") else NA,
            worse_vs_swt_off=int(a["worse"].sum()) if name.startswith("SWT-") else NA,
            bp_cpu_s=round(cpu,6), post_cpu_s=round(a["cpu_s"].sum(),6),
            total_us_per_frame=round((cpu+a["cpu_s"].sum())*1e6/n,5)))
    write(run/info["path"]/"result.csv", rows)
    if events:
        write(run/info["path"]/"outcomes.csv", events)
    return rows


def paired(all_obs):
    pairs, quality = [], []
    for (code,p), by_t in all_obs.items():
        keys = sorted(by_t)
        common = np.logical_and.reduce([by_t[t]["fail"] for t in keys])
        for t in keys:
            ob = by_t[t]
            assert np.array_equal(common, by_t[keys[-1]]["fail"])
            for (name,l), (wrong,first) in ob["arms"].items():
                if name not in EXACT:
                    continue
                quality.append(dict(code=code, p=p, Tmax=t, common_failed_through=keys[-1], method=name, L=l,
                    frames=common.sum(), mean_logloss=avg(ob["loss"][common]), hard_error=avg(ob["hard"][common]),
                    hit_rate=avg(first[common]>0), error_rate=avg(wrong[common])))
        configs = [(t, a, l) for t in keys for a,l in by_t[t]["arms"]]
        for (t1,a,l1),(t2,b,l2) in itertools.combinations(configs,2):
            if t1 != t2 and (a,l1) != (b,l2):
                continue
            if t1 == t2 and l1 != l2 and a != b and min(l1,l2):
                continue
            w1,_ = by_t[t1]["arms"][a,l1]
            w2,_ = by_t[t2]["arms"][b,l2]
            oo, of, fo, ff = np.bincount(2*w1+w2, minlength=4)
            n = len(w1)
            diff = (of-fo)/n
            radius = 1.96*math.sqrt(max(0,((of+fo)/n-diff**2)/(n-1)))
            pairs.append(dict(code=code,p=p,T_A=t1,A=a,L_A=l1,T_B=t2,B=b,L_B=l2,n=n,
                both_ok=oo,A_ok_B_fail=of,A_fail_B_ok=fo,both_fail=ff,delta_B_minus_A=diff,
                approx_lo95=diff-radius if of+fo>=30 else NA, approx_hi95=diff+radius if of+fo>=30 else NA))
    return pairs, quality


def main(run, raw):
    points = [json.loads(s) for s in (run/"manifest.jsonl").read_text().splitlines()]
    points = [p for p in points if p["type"]=="point"]
    assert len(points)==34 and all(p["returncode"]==0 for p in points)
    hist, summary, observations = [], [], {}
    for info in sorted(points, key=lambda p:(p["code"],p["p"],p["Tmax"])):
        summary.extend(summarize(info, run, raw, hist, observations))
    pairs, quality = paired(observations)
    for name,rows in [("summary",summary), ("search_histograms",hist), ("paired_comparison",pairs),
                      ("common_failures",quality)]:
        write(run/(name+".csv"),rows)
        print(name,len(rows))


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
