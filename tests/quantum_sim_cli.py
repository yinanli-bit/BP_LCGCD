"""Check the configured experiments, actual BP counts, shared frames and replay."""
import csv
from pathlib import Path
import re
import subprocess
import sys

exe, root, output = map(Path, sys.argv[1:4])
output.mkdir(parents=True, exist_ok=True)
sys.dont_write_bytecode = True
sys.path.insert(0, str(root / "tools"))
import generate_qldpc

# A3 supports the usual delta=2/4/6/8 settings without relying on ignored assets.
generate_qldpc.save_stabilizers(output, *generate_qldpc.build_code("A3"))
hx, hz = output / "hx.txt", output / "hz.txt"
fields = ["p", "experiment", "algorithm", "frames", "failures", "ler", "bp_iterations",
          "avg_bp_iterations", "lc_searches", "avg_lc_searches", "bp_mode"]

for option in ([], ["--help"], ["-h"]):
    result = subprocess.run([str(exe)] + option, capture_output=True, text=True)
    assert result.returncode == 0 and "--quantum" in result.stdout
removed = subprocess.run([str(exe), "--demo-slva"], capture_output=True)
assert removed.returncode == 2


def run(name, start, stop, step, frames=8, failures=0):
    path = output / f"{name}.csv"
    command = [str(exe), "--quantum", str(hx), str(hz), str(start), str(stop), str(step),
               str(frames), str(failures), "2026", str(path)]
    result = subprocess.run(command, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True, timeout=20)
    assert result.returncode == 0, result.stderr
    # Read the startup parameter summaries, so editing main.c's array does not
    # require hard-coding its experiment names or T values again in this test.
    configs = {name: (algorithm, int(t), mode, int(limit), post) for name, algorithm, t, mode, limit, post
               in re.findall(r"^(.+): (QNMS|BP-LCGCD) BP=(\d+) \((fixed|normal)\).*limit=(\d+) post=(always|on_failure)",
                             result.stderr, re.MULTILINE)}
    assert configs
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        assert reader.fieldnames == fields
        rows = list(reader)
    for row in rows:
        n = int(row["frames"])
        algorithm, t, mode, limit, post = configs[row["experiment"]]
        assert row["algorithm"] == algorithm and row["bp_mode"] == mode
        assert float(row["ler"]) == int(row["failures"]) / n
        assert float(row["avg_bp_iterations"]) == int(row["bp_iterations"]) / n
        assert 1 <= float(row["avg_bp_iterations"]) <= t
        if mode == "fixed":
            assert int(row["bp_iterations"]) == n * t
        assert float(row["avg_lc_searches"]) == int(row["lc_searches"]) / n
        if algorithm == "QNMS":
            assert int(row["lc_searches"]) == 0
        else:
            if limit:
                assert int(row["lc_searches"]) <= limit*n
            if post == "always":
                assert int(row["lc_searches"]) >= n
    assert [row["experiment"] for row in rows[:len(configs)]] == list(configs)
    return rows, path


golden, path = run("fixed", .12, .12, .04)
names = [row["experiment"] for row in golden]
assert {row["frames"] for row in golden} == {"8"}
_, replay = run("replay", .12, .12, .04)
assert path.read_bytes() == replay.read_bytes()

multi, _ = run("multi", .04, .12, .04)
count = len(names)
assert len(multi) == 3*count
for point in range(3):
    cases = multi[count*point:count*point+count]
    assert [row["experiment"] for row in cases] == names
    assert abs(float(cases[0]["p"]) - (.04 + point*.04)) < 1e-15
    assert {row["frames"] for row in cases} == {"8"}
    single, _ = run(f"single{point}", cases[0]["p"], cases[0]["p"], .04)
    assert cases == single

stopped, _ = run("stopped", .12, .12, .04, failures=2)
assert len({row["frames"] for row in stopped}) == 1
if int(stopped[0]["frames"]) < 8:
    assert all(int(row["failures"]) >= 2 for row in stopped)
bad = subprocess.run([str(exe), "--quantum", str(hx), str(hz), ".1", ".2", "0",
                      "64", "0", "2026", str(output / "bad.csv")], capture_output=True)
assert bad.returncode == 2
print("Quantum CLI passed: configured BP rounds/modes, post policy, shared frames, point loop, replay and common stop")
