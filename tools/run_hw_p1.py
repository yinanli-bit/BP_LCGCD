#!/usr/bin/env python3
"""Run the Surface Code baseline from the repository root. Use a new run ID."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import time

import generate_qldpc
from check_hw_p1 import check

ROOT = Path("results/bp_gcd_hw_phase1")
SOURCE = "244120999f4144c8f947760bd99c8e80480cb5aa"
PREVIOUS = "20261214-exact01"
CODES = ("surface_d9", "surface_d5", "surface_d7")
PERCENT = (10, 7, 5, 3)
METHODS = ["PW-OFF", "SWT-OFF", "SWT-TRIVIAL", "SWT-DAI"]
SEEDS = {"validation": 2026, "main": 2026, "confirmation": 2027, "budget_check": 2028}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def points(group):
    if group == "validation":
        for code in ("surface_d3", "surface_d5"):
            for p in (3, 8, 12):
                yield "smoke", code, p, 8, 2000, [1,16,64,128], False
    elif group == "main":
        for code in CODES:
            for t in (8,32,16,4,2):
                for p in (PERCENT if t in (8,32) else (10,5)):
                    yield ("larger" if t == 8 else "iteration_sweep", code, p, t, 20000,
                           [16,64,128,256], t == 8)
    elif group == "confirmation":
        for code in CODES:
            for p in PERCENT:
                yield "points", code, p, 8, 50000, [128], False
    elif group == "budget_check":
        for code,limits in (("surface_d5",[64,128]),("surface_d9",[128,256])):
            for p in (5,10):
                yield "points", code, p, 8, 30000, limits, False
    else:
        raise ValueError(group)


def git(*args):
    return subprocess.check_output(["git", *args], text=True).strip()


def previous(group, path):
    base = ROOT/PREVIOUS
    if group == "confirmation":
        base /= "confirmation"
    return subprocess.check_output(["git", "show", f"{SOURCE}:{base/path}"])


def prepare(run, build):
    binary = build/"quantum_exact_sim"
    sources = [Path("CMakeLists.txt"), *Path("include").rglob("*.h*"), *Path("src").rglob("*.c*"),
               Path("tools/generate_qldpc.py"), Path("tests/quantum_exact_test.cpp")]
    entry = dict(type="source", head=git("rev-parse","HEAD"), submodule=git("submodule","status"),
                 decoder_changes=git("status","--short","--","CMakeLists.txt","src","include").splitlines(),
                 executable=str(binary), sha256=digest(binary), files={str(x):digest(x) for x in sorted(sources)},
                 build="Release QUANTIZATION_MODE=OFF", noise="independent uniform depolarizing code-capacity",
                 alpha=.625, fixed_iterations=False, stopping="fixed N frames [0,N), no failure cutoff",
                 methods=METHODS, legacy="main T8 only: LC-GCD and dynamic MREIS LCOSD, delta=8 L=128 PW-OFF")
    matrices = {}
    for code in ("surface_d3", *CODES):
        path = build/"matrices"/code
        hx, hz = generate_qldpc.build_code(code)
        ranks = generate_qldpc.verify(code,hx,hz)
        generate_qldpc.save_stabilizers(path,hx,hz)
        matrices[code] = dict(type="matrix",code=code,n=hx.cols,rank=sum(ranks),Kb=2*hx.cols-sum(ranks),
                              equivalent_command=f"python3 tools/generate_qldpc.py --code {code}",
                              files={str(f):digest(f) for f in sorted(path.glob("h?.txt"))})
    return entry, matrices


def subset(root, group):
    return root if group=="main" else root/group


def run_group(run, build, group, jobs, reuse, header, matrices):
    dest = subset(run,group)
    raw = subset(build/run.name,group)
    dest.mkdir(parents=True,exist_ok=True)
    todo = list(points(group))
    seed = SEEDS[group]
    archive = {}
    if reuse and group!="budget_check":
        old = [json.loads(s) for s in previous(group,"manifest.jsonl").splitlines()]
        assert old[0]["sha256"] == header["sha256"]
        archive = {i["path"]:i for i in old if i["type"]=="point"}
        for item in map(json.loads, previous("main","manifest.jsonl").splitlines()):
            if item["type"]=="matrix" and item["code"] in matrices:
                assert list(item["files"].values()) == list(matrices[item["code"]]["files"].values())

    def execute(point):
        phase, code, percent, t, frames, limits, legacy = point
        rel = Path(phase,code,f"p{percent:02}_T{t:02}")
        output = dest/rel
        output.mkdir(parents=True,exist_ok=False)
        frames_csv = raw/rel/"frames.csv"
        frames_csv.parent.mkdir(parents=True,exist_ok=False)
        path = build/"matrices"/code
        cmd = list(map(str,[build/"quantum_exact_sim",path/"hx.txt",path/"hz.txt",percent/100,
                             frames,t,seed,int(legacy),*limits]))
        info = dict(type="point", path=str(rel), code=code, phase=phase, p=percent/100, Tmax=t,
                    frames=frames, limits=limits, seed=seed, legacy=legacy, command=cmd)
        if reuse and (group=="validation" or code=="surface_d7"):
            key = Path(PREVIOUS,code,rel.name) if group=="confirmation" else rel
            original = archive[str(key)]
            assert original["command"][3:] == cmd[3:] and original["returncode"]==0
            source = reuse/("confirmation" if group=="confirmation" else PREVIOUS)/key/"frames.csv"
            shutil.copyfile(source,frames_csv)
            (output/"check.log").write_bytes(previous(group,key/"check.log"))
            info.update(origin="reuse", source_commit=SOURCE, source_path=str(key), returncode=0)
        else:
            print("start",group,rel,flush=True)
            start = time.monotonic()
            with frames_csv.open("x") as stream, (output/"check.log").open("x") as log:
                proc = subprocess.run(cmd,stdout=stream,stderr=log)
            info.update(origin="simulation", returncode=proc.returncode,wall_s=round(time.monotonic()-start,3))
            proc.check_returncode()
        info["trace_sha256"] = digest(frames_csv)
        print(info["origin"],group,rel,info.get("wall_s",""),flush=True)
        return info

    with (dest/"manifest.jsonl").open("x") as log:
        print(json.dumps(dict(header,group=group,seed=seed)), file=log,flush=True)
        for code in sorted({p[1] for p in todo}):
            print(json.dumps(matrices[code]),file=log,flush=True)
        with ThreadPoolExecutor(jobs) as pool:
            for result in pool.map(execute,todo):
                print(json.dumps(result),file=log,flush=True)
    if group=="validation":
        (dest/"evidence").mkdir(exist_ok=True)
        check(dest,raw)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_id")
    parser.add_argument("--build",type=Path,default=Path("build/hwp1r"))
    parser.add_argument("--jobs",type=int,default=10)
    parser.add_argument("--reuse-cache",type=Path,help="optional previous local build tree; requires original commit")
    a=parser.parse_args()
    if not __debug__ or a.jobs<1 or Path(a.run_id).name!=a.run_id or a.run_id in ("",".."):
        parser.error("use normal Python, positive jobs and a new run ID")
    run=ROOT/a.run_id
    run.mkdir(parents=True,exist_ok=False)
    (a.build/a.run_id).mkdir(exist_ok=False)
    header,matrices=prepare(run,a.build)
    for group in SEEDS:
        run_group(run,a.build,group,a.jobs,a.reuse_cache,header,matrices)


if __name__=="__main__":
    main()
