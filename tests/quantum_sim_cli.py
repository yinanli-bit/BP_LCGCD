"""Check shared sample prefixes, independent stopping, BP reuse and global p points."""
import csv
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

exe, root, output = map(Path, sys.argv[1:4])
output.mkdir(parents=True, exist_ok=True)
sys.dont_write_bytecode = True
sys.path.insert(0, str(root / "tools"))
import generate_qldpc

# A3 supports the usual delta=2/4/6/8 settings without relying on ignored assets.
generate_qldpc.save_stabilizers(output, *generate_qldpc.build_code("A3"))
hx, hz = output / "hx.txt", output / "hz.txt"
fields = ["p", "experiment", "algorithm", "frames", "failures", "ler", "bp_iterations",
          "avg_bp_iterations", "lc_searches", "avg_lc_searches", "bp_mode",
          "post_invocations", "post_seconds", "avg_post_seconds", "post_candidates", "avg_post_candidates"]
time_fields = {"post_seconds", "avg_post_seconds"}


def deterministic(rows):
    return [{key: value for key, value in row.items() if key not in time_fields} for row in rows]

for option in ([], ["--help"], ["-h"]):
    result = subprocess.run([str(exe)] + option, capture_output=True, text=True)
    assert result.returncode == 0 and "--quantum" in result.stdout
removed = subprocess.run([str(exe), "--demo-slva"], capture_output=True)
assert removed.returncode == 2


def run(name, start, stop, step, frames=8, failures=0):
    path = output / f"{name}.csv"
    path.unlink(missing_ok=True)  # Only this test's disposable build artifacts.
    command = [str(exe), "--quantum", str(hx), str(hz), str(start), str(stop), str(step),
               str(frames), str(failures), "2026", str(path)]
    result = subprocess.run(command, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True, timeout=20)
    assert result.returncode == 0, result.stderr
    # Read the startup parameter summaries, so editing main.c's array does not
    # require hard-coding its experiment names or T values again in this test.
    configs = {name: (algorithm, int(t), mode, float(scale), int(limit), post)
               for name, algorithm, t, mode, scale, limit, post
               in re.findall(r"^(.+): (QNMS|BP-OSD|BP-LCGCD|qOSD-10) BP=(\d+) \((fixed|normal)\) scale=(\S+).*limit=(\d+) post=(always|on_failure)",
                             result.stderr, re.MULTILINE)}
    assert configs
    text = path.read_text()
    assert text.startswith("# BP_LCGCD quantum simulation configuration\n")
    metadata = [line for line in text.splitlines() if line.startswith("#")]
    assert f"# hx={hx}" in metadata and f"# hz={hz}" in metadata
    global_config = dict(re.findall(r"(\w+)=([^\s]+)", "\n".join(
        line for line in metadata if not line.startswith("# experiment="))))
    assert float(global_config["p_start"]) == float(start)
    assert float(global_config["p_stop"]) == float(stop)
    assert float(global_config["p_step"]) == float(step)
    assert int(global_config["max_frames"]) == frames
    assert int(global_config["max_logical_failures"]) == failures
    assert int(global_config["seed"]) == 2026
    assert global_config["stopping"] == "per_experiment"
    assert (int(global_config["n"]), int(global_config["k"]), int(global_config["m"])) == (48, 6, 48)
    experiment_metadata = [line for line in metadata if line.startswith("# experiment=")]
    assert len(experiment_metadata) == len(configs)
    lists = {}
    for line, (name, (algorithm, t, mode, scale, limit, post)) in zip(experiment_metadata, configs.items()):
        assert line.startswith(f"# experiment={name} algorithm={algorithm} ")
        settings = dict(re.findall(r"(\w+)=([^\s]+)", line))
        lists[name] = (int(settings.get("alpha_count", 0)), int(settings.get("alpha_keep", 1)),
                       [float(a) for a in settings.get("alphas", "").split(";") if a])
        assert int(settings["bp_iterations"]) == t
        assert settings["bp_fixed_iterations"] == ("true" if mode == "fixed" else "false")
        assert math.isclose(float(settings["nms_scale"]), scale, rel_tol=1e-5)
        if algorithm == "qOSD-10":
            assert settings["osd_order"] == "10" and settings["osd_l_max"] == "1024"
            assert settings["post_policy"] == "on_failure" and "candidate_limit" not in settings
        elif algorithm in {"BP-LCGCD", "BP-OSD"}:
            assert int(settings["candidate_limit"]) == limit and settings["post_policy"] == post
            assert settings["stop_policy"] in {"trivial", "dai", "disabled"}
            assert settings["score_mode"] in {"POSTERIOR_SWT", "PRIOR_WEIGHT"}
            if algorithm == "BP-OSD":
                assert "osd_order" not in settings
                assert settings["osd_representation"] == "joint_xz" and settings["basis"] == "dynamic_mreis"
                assert settings["delta_scope"] == "global" and settings["list_scope"] == "pauli_candidates"
                assert int(settings["mreis_length"]) == int(global_config["search_dimension"])+int(settings["delta"])
                assert "pairing" not in settings and settings["stop_policy"] == "disabled"
    with path.open(newline="") as stream:
        reader = csv.DictReader(line for line in stream if not line.startswith("#"))
        assert reader.fieldnames[:len(fields)] == fields
        assert reader.fieldnames[len(fields):] == [
            "score_mode", "bp_calls", "bp_branches", "bp_branch_iterations", "phase1_failed_frames",
            "phase2_bp_branches", "phase2_bp_iterations", "phase2_all_failed_frames", "lc_branch_calls",
            "budget_stops", "exhausted_stops", "resource_stops", "trivial_stops", "dai_stops",
            "no_candidate_frames", "syndrome_mismatch_frames", "program_bp_calls", "program_bp_iterations", "point_stop"]
        rows = list(reader)
    for row in rows:
        n = int(row["frames"])
        assert n > 0 and (frames == 0 or n <= frames)
        if failures:
            assert int(row["failures"]) <= failures
        if row["point_stop"] == "failure_target":
            assert failures and int(row["failures"]) == failures
        else:
            assert row["point_stop"] == "max_limit" and n == frames
            assert not failures or int(row["failures"]) < failures
        algorithm, t, mode, scale, limit, post = configs[row["experiment"]]
        alpha_count, alpha_keep, alphas = lists[row["experiment"]]
        phase1_failed = int(row["phase1_failed_frames"])
        assert row["algorithm"] == algorithm and row["bp_mode"] == mode
        assert float(row["ler"]) == int(row["failures"]) / n
        assert float(row["avg_bp_iterations"]) == int(row["bp_iterations"]) / n
        assert 1 <= float(row["avg_bp_iterations"]) <= t*(1+alpha_count)
        assert int(row["bp_branches"]) == n+alpha_count*phase1_failed
        assert int(row["bp_calls"]) == n+sum(a != scale for a in alphas)*phase1_failed
        assert int(row["phase2_bp_branches"]) == alpha_count*phase1_failed
        if mode == "fixed":
            assert int(row["bp_iterations"]) == n * t
        assert float(row["avg_lc_searches"]) == int(row["lc_searches"]) / n
        invocations, candidates = int(row["post_invocations"]), int(row["post_candidates"])
        seconds, average = float(row["post_seconds"]), float(row["avg_post_seconds"])
        assert 0 <= invocations <= n and candidates >= invocations
        assert math.isfinite(seconds) and seconds >= 0
        assert average == (seconds / invocations if invocations else 0)
        assert float(row["avg_post_candidates"]) == candidates / n
        if algorithm == "QNMS":
            assert int(row["lc_searches"]) == 0
            assert invocations == candidates == seconds == average == 0
        elif algorithm == "qOSD-10":
            assert int(row["lc_searches"]) == 0 and candidates == 1024 * invocations
        elif algorithm == "BP-OSD":
            assert int(row["lc_searches"]) == int(row["lc_branch_calls"]) == 0
            assert invocations == phase1_failed and candidates <= limit*invocations
            assert sum(int(row[k]) for k in ("budget_stops", "exhausted_stops", "resource_stops")) == invocations
            assert int(row["trivial_stops"]) == int(row["dai_stops"]) == 0
            assert int(row["resource_stops"]) == int(row["no_candidate_frames"]) == int(row["syndrome_mismatch_frames"]) == 0
        else:
            assert int(row["lc_searches"]) == candidates
            if limit:
                assert int(row["lc_searches"]) <= limit*n*alpha_keep
            if post == "always":
                assert invocations == n
            if alpha_count:
                assert invocations == int(row["phase2_all_failed_frames"]) <= phase1_failed
            elif post == "on_failure":
                assert invocations == phase1_failed
            assert int(row["lc_branch_calls"]) == invocations*alpha_keep
            assert sum(int(row[k]) for k in ("budget_stops", "exhausted_stops", "resource_stops",
                                             "trivial_stops", "dai_stops")) == int(row["lc_branch_calls"])
            assert int(row["resource_stops"]) == int(row["no_candidate_frames"]) == int(row["syndrome_mismatch_frames"]) == 0
    points = list(dict.fromkeys(row["p"] for row in rows))
    calls = re.search(r"^test_qbp_calls=(\d+)$", result.stderr, re.MULTILINE)
    if exe.name == "quantum_sim_shared_bp":
        assert calls
    if calls:
        assert int(calls.group(1)) == sum(int(next(r for r in rows if r["p"] == p)["program_bp_calls"])
                                         for p in points)
    for point in points:
        cases = [row for row in rows if row["p"] == point]
        for left in cases:
            for right in cases:
                a, b = configs[left["experiment"]], configs[right["experiment"]]
                if a[1:4] == b[1:4] and left["frames"] == right["frames"]:
                    assert int(left["bp_branch_iterations"])-int(left["phase2_bp_iterations"]) == (
                        int(right["bp_branch_iterations"])-int(right["phase2_bp_iterations"]))
                    if (a[0] == "BP-OSD" and b[0] == "BP-LCGCD" and b[5] == "on_failure"
                            and not lists[right["experiment"]][0]):
                        assert left["post_invocations"] == right["post_invocations"]
    assert [row["experiment"] for row in rows[:len(configs)]] == list(configs)
    for point in points:
        cases = [row for row in rows if row["p"] == point]
        groups = {}
        for row in cases:
            groups.setdefault(configs[row["experiment"]][1:4], []).append(row)
        longest = [max(group, key=lambda r: int(r["frames"])) for group in groups.values()]
        expected_calls = sum(int(r["frames"]) for r in longest) + sum(
            int(r["bp_calls"])-int(r["frames"]) for r in cases)
        assert {int(r["program_bp_calls"]) for r in cases} == {expected_calls}
        expected_iterations = sum(int(r["bp_branch_iterations"])-int(r["phase2_bp_iterations"]) for r in longest) + sum(
            int(r["bp_iterations"])-int(r["bp_branch_iterations"])+int(r["phase2_bp_iterations"]) for r in cases)
        assert {int(r["program_bp_iterations"]) for r in cases} == {expected_iterations}
    return rows, path


golden, path = run("fixed", .12, .12, .04)
names = [row["experiment"] for row in golden]
assert {row["frames"] for row in golden} == {"8"}
replay, _ = run("replay", .12, .12, .04)
assert deterministic(golden) == deterministic(replay)
saved = path.read_bytes()
duplicate = subprocess.run([str(exe), "--quantum", str(hx), str(hz), ".12", ".12", ".04",
                            "8", "0", "2026", str(path)], capture_output=True)
assert duplicate.returncode == 4 and path.read_bytes() == saved

multi, _ = run("multi", .04, .12, .04)
count = len(names)
assert len(multi) == 3*count
for point in range(3):
    cases = multi[count*point:count*point+count]
    assert [row["experiment"] for row in cases] == names
    assert abs(float(cases[0]["p"]) - (.04 + point*.04)) < 1e-15
    assert {row["frames"] for row in cases} == {"8"}
    single, _ = run(f"single{point}", cases[0]["p"], cases[0]["p"], .04)
    assert deterministic(cases) == deterministic(single)

stopped, _ = run("stopped", .12, .12, .04, frames=32, failures=3)
assert all(int(row["failures"]) == 3 and row["point_stop"] == "failure_target" for row in stopped)
assert len({row["frames"] for row in stopped}) > 1
unlimited, _ = run("unlimited", .12, .12, .04, frames=0, failures=3)
assert deterministic(unlimited) == deterministic(stopped)
# Each completed experiment must equal decoding only its own fixed prefix.
excluded = time_fields | {"program_bp_calls", "program_bp_iterations", "point_stop"}
for row in stopped:
    prefix, _ = run("prefix_"+row["experiment"], .12, .12, .04, frames=int(row["frames"]))
    expected = next(r for r in prefix if r["experiment"] == row["experiment"])
    assert {k: v for k, v in row.items() if k not in excluded} == {
        k: v for k, v in expected.items() if k not in excluded}
# Reaching the failure target on the last allowed frame takes precedence.
frame_cap = min(int(row["frames"]) for row in stopped)
mixed, _ = run("mixed_limits", .12, .12, .04, frames=frame_cap, failures=3)
assert all(int(row["frames"]) == frame_cap for row in mixed)
assert {row["point_stop"] for row in mixed} == {"failure_target", "max_limit"}
bad = subprocess.run([str(exe), "--quantum", str(hx), str(hz), ".1", ".2", "0",
                      "64", "0", "2026", str(output / "bad.csv")], capture_output=True)
assert bad.returncode == 2
no_limit = subprocess.run([str(exe), "--quantum", str(hx), str(hz), ".1", ".1", "1",
                           "0", "0", "2026", str(output / "no_limit.csv")], capture_output=True)
assert no_limit.returncode == 2

# Run the actual global script in a disposable workspace, using only one frame per p.
with tempfile.TemporaryDirectory(dir=output, prefix="global-script-") as temporary:
    workspace = Path(temporary)
    script = workspace / "run_quantum_sim.sh"
    shutil.copyfile(root / "run_quantum_sim.sh", script)
    generate_qldpc.save_stabilizers(workspace / "assets/quantum/surface_d3", *generate_qldpc.surface_code(3))
    destination = workspace / "results"
    env = dict(os.environ, EXECUTABLE=str(exe), MAX_FRAMES="1", MAX_LOGICAL_FAILURES="0", SEED="2026")
    command = ["bash", str(script), "surface_d3", str(destination)]
    result = subprocess.run(command, env=env, capture_output=True, text=True, timeout=20)
    assert result.returncode == 0, result.stderr
    combined = destination / "result.csv"
    original = combined.read_bytes()
    with combined.open() as stream:
        combined_rows = list(csv.DictReader(line for line in stream if not line.startswith("#")))
    assert len(combined_rows) == 8*len(names)
    assert sorted({float(row["p"]) for row in combined_rows}) == [.001, .01, .03, .06, .1, .16, .24, 10**-.5]
    assert all(row["frames"] == "1" and row["point_stop"] == "max_limit" for row in combined_rows)
    assert len(list(destination.glob("p*/result.csv"))) == 8
    repeated = subprocess.run(command, env=env, capture_output=True, text=True)
    assert repeated.returncode == 2 and combined.read_bytes() == original
print("Quantum CLI passed: independent stops, shared BP after group owner stops, prefix replay and 8-point script")
