"""Tail diagnostics on common frame IDs with unmatched syndrome through Tmax=32."""
import json
from pathlib import Path
import sys

import numpy as np

from summarize_hw_p1 import write


def posterior(run,raw):
    groups = {}
    for p in map(json.loads,(run/"manifest.jsonl").read_text().splitlines()):
        if p.get("phase") not in ("larger","iteration_sweep"):
            continue
        with (raw/p["path"]/"frames.csv").open() as stream:
            a = np.loadtxt((line for line in stream if ",QNMS," in line), delimiter=",",
                           usecols=[0,22,23,24])
        assert np.array_equal(a[:,0],np.arange(p["frames"]))
        groups.setdefault((p["code"],p["p"]),{})[p["Tmax"]]=a
    rows = []
    for (code,p),by_t in sorted(groups.items()):
        ids = np.flatnonzero(by_t[32][:,1]==0)
        for t,a in sorted(by_t.items()):
            assert not a[ids,1].any()
            loss = a[ids,2]
            assert np.isfinite(loss).all()
            q = np.quantile(loss,[.5,.95,.99,.999,1],method="inverted_cdf")
            rows.append(dict(code=code,p=p,Tmax=t,common_failed_through=32,frames=len(loss),
                             mean=loss.mean(),p50=q[0],p95=q[1],p99=q[2],p999=q[3],maximum=q[4],
                             max_frame=ids[loss.argmax()],above_1=(loss>1).sum(),above_100=(loss>100).sum(),
                             hard_error=a[ids,3].mean()))
    write(run/"posterior_tail.csv",rows)


if __name__=="__main__":
    posterior(*map(Path,sys.argv[1:]))
