"""Posterior tail on frame IDs still unmatched through the largest BP cap."""
import numpy as np


def tails(observations):
    rows = []
    for (code,p),by_t in sorted(observations.items()):
        cap = max(by_t)
        ids = np.flatnonzero(by_t[cap]["fail"])
        for t,a in sorted(by_t.items()):
            assert a["fail"][ids].all()
            loss = a["loss"][ids]
            assert np.isfinite(loss).all()
            q = np.quantile(loss,[.5,.95,.99,.999,1],method="inverted_cdf") if len(ids) else ["NA"]*5
            rows.append(dict(code=code,p=p,Tmax=t,common_failed_through=cap,frames=len(ids),
                             mean=loss.mean() if len(ids) else "NA",p50=q[0],p95=q[1],p99=q[2],p999=q[3],
                             maximum=q[4], max_frame=ids[loss.argmax()] if len(ids) else "NA",
                             above_1=(loss>1).sum(), above_100=(loss>100).sum(),
                             hard_error=a["hard"][ids].mean() if len(ids) else "NA"))
    return rows
