"""Second seed, fixed 50k frames at the caps selected from the main study."""
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys

from run_hw_p1 import digest, execute
from summarize_hw_p1 import paired, summarize, write


def confirm(main, build):
    info = list(map(json.loads, (main/"manifest.jsonl").read_text().splitlines()))
    binary = build/"quantum_exact_sim"
    assert digest(binary) == info[0]["sha256"]
    assert (main/"summary.csv").is_file()
    for r in info:
        if r["type"]=="matrix":
            assert all(digest(Path(f))==sha for f,sha in r["files"].items())
    dest = main/"confirmation"
    dest.mkdir()
    # execute() creates temporary frame CSVs under build/<run name>/<phase>.
    # Use a unique phase component per parent run to avoid cross-run collisions.
    todo = [(main.name,c,p,t,50000,limits,False) for c,t,limits in
            [("surface_d7",8,[128]), ("A2",32,[16,64,128])] for p in (3,5,7,10)]
    with (dest/"manifest.jsonl").open("x") as log:
        print(json.dumps(dict(type="confirmation",seed=2027,alpha=.625,fixed_iterations=False,
                              source="../manifest.jsonl",sha256=digest(binary),stop="fixed 50000, no failure cutoff",
                              plan=todo)),file=log)
    with ThreadPoolExecutor(8) as pool:
        points=list(pool.map(lambda point: execute(dest,build,binary,point,2027),todo))
    hist, rows, obs = [], [], {}
    for p in points:
        rows.extend(summarize(p,dest,build/dest.name,hist,obs))
    pairs,_=paired(obs)
    write(dest/"summary.csv",rows)
    write(dest/"paired_comparison.csv",pairs)
    write(dest/"search_histograms.csv",hist)
    print("PASS",len(rows),"summaries",len(pairs),"paired tables")


if __name__ == "__main__":
    confirm(*map(Path,sys.argv[1:]))
