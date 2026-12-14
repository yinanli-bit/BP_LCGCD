#!/usr/bin/env python3
"""Run from the repository root. Never reuse a run ID."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

import generate_qldpc

ROOT = Path("results/bp_gcd_hw_phase1")
SEED = 2026


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def points():
    for code in ("surface_d3", "surface_d5"):
        for p in (3, 8, 12):
            yield "smoke", code, p, 8, 2000, [1, 16, 64, 128], False
    for code in ("surface_d7", "A2"):
        for t in (8, 32, 16, 4, 2):
            for p in ((10, 7, 5, 3) if t in (8, 32) else (10, 5)):
                yield ("larger" if t == 8 else "iteration_sweep", code, p, t, 20000,
                       [16, 64, 128, 256], t == 8)


def prepare(run, build):
    run.mkdir(parents=True, exist_ok=True)
    (run / "evidence").mkdir(exist_ok=True)
    manifest = run / "manifest.jsonl"
    with manifest.open("x") as log:
        def git(*args):
            return subprocess.check_output(["git", *args], text=True).strip()
        binary = build / "quantum_exact_sim"
        status = git("status", "--short", "--untracked-files=all", "--", ".", ":!results")
        sources = [Path("CMakeLists.txt"), *Path("include").rglob("*.h*"), *Path("src").rglob("*.c*"),
                   Path("tools/generate_qldpc.py"), Path("tests/quantum_exact_test.cpp")]
        entry = dict(type="source", head=git("rev-parse", "HEAD"), status=status.splitlines(),
                     submodule=git("submodule", "status"), executable=str(binary), sha256=digest(binary),
                     files={str(x): digest(x) for x in sorted(sources)}, build="Release QUANTIZATION_MODE=OFF",
                     noise="independent uniform depolarizing code-capacity", alpha=.625,
                     fixed_iterations=False, seed=SEED, stopping="fixed N frames [0,N), no failure cutoff",
                     methods=["PW-OFF", "SWT-OFF", "SWT-TRIVIAL", "SWT-DAI"],
                     legacy="T8 larger: LC-GCD and dynamic MREIS LCOSD, delta=8 L=128 PW-OFF")
        print(json.dumps(entry), file=log)
        for code in sorted({p[1] for p in points()}):
            path = build / "matrices" / code
            hx, hz = generate_qldpc.build_code(code)
            ranks = generate_qldpc.verify(code, hx, hz)
            generate_qldpc.save_stabilizers(path, hx, hz)
            print(json.dumps(dict(type="matrix", code=code, n=hx.cols, rank=sum(ranks), Kb=2*hx.cols-sum(ranks),
                                  equivalent_command=f"python3 tools/generate_qldpc.py --code {code}",
                                  files={str(f): digest(f) for f in sorted(path.glob("h?.txt"))})), file=log)
    return binary


def execute(run, build, binary, point, seed=SEED):
    phase, code, percent, t, frames, limits, legacy = point
    relative = Path(phase, code, f"p{percent:02}_T{t:02}")
    dest = run / relative
    dest.mkdir(parents=True, exist_ok=False)
    path = build / "matrices" / code
    cmd = list(map(str, [binary, path/"hx.txt", path/"hz.txt", percent/100, frames, t, seed, int(legacy), *limits]))
    raw = build / run.name / relative
    raw.mkdir(parents=True, exist_ok=False)
    print("start", relative, flush=True)
    start = time.monotonic()
    with (raw/"frames.csv").open("x") as csv, (dest/"check.log").open("x") as log:
        proc = subprocess.run(cmd, stdout=csv, stderr=log)
    info = dict(type="point", path=str(relative), code=code, phase=phase, p=percent/100, Tmax=t, frames=frames,
                limits=limits, legacy=legacy, command=cmd, returncode=proc.returncode,
                wall_s=round(time.monotonic()-start, 3))
    with (run/"manifest.jsonl").open("a") as log:
        print(json.dumps(info), file=log)
    proc.check_returncode()
    print("done", relative, info["wall_s"], flush=True)
    return info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_id")
    parser.add_argument("--build", type=Path, default=Path("build/hwp1"))
    parser.add_argument("--jobs", type=int, default=10)
    parser.add_argument("--phase", choices=["smoke", "large", "all"], default="all")
    a = parser.parse_args()
    if Path(a.run_id).name != a.run_id or a.run_id in ("", ".."):
        parser.error("run_id must be a new directory name")
    run = ROOT/a.run_id
    binary = a.build/"quantum_exact_sim" if a.phase == "large" else prepare(run, a.build)
    for smoke in (True, False):
        if a.phase != "all" and smoke != (a.phase == "smoke"):
            continue
        if not smoke:
            assert (run/"evidence/smoke.ok").is_file()
            header = json.loads((run/"manifest.jsonl").read_text().splitlines()[0])
            assert digest(binary) == header["sha256"]
        todo = [p for p in points() if (p[0] == "smoke") == smoke]
        with ThreadPoolExecutor(a.jobs) as pool:
            list(pool.map(lambda point: execute(run, a.build, binary, point), todo))
        script = "tools/check_hw_p1.py" if smoke else "tools/summarize_hw_p1.py"
        subprocess.run([sys.executable, script, str(run), str(a.build/run.name)], check=True)


if __name__ == "__main__":
    main()
