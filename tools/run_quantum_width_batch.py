#!/usr/bin/env python3
"""Build each numeric configuration once; run the existing quantum simulation CLI."""
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import threading


root = Path(sys.argv[1]).resolve()
build = Path(os.environ["BUILD_DIR"]).resolve()
codes = os.environ["CODES"].split()
groups = [dict(name=line.split("|")[0], widths=list(map(int, line.split("|")[1].split())))
          for line in os.environ["WIDTH_CASES"].splitlines()]
settings = dict(codes=codes, groups=groups, deltas=os.environ["DELTAS"].split(),
                p_points=os.environ["P_POINTS"].split(), max_frames=int(os.environ["MAX_FRAMES"]),
                failure_target=int(os.environ["MAX_LOGICAL_FAILURES"]), seed=int(os.environ["SEED"]),
                parallel=int(os.environ["PARALLEL"]), build_jobs=int(os.environ["BUILD_JOBS"]),
                build_dir=str(build), include_float=True,
                cmake=dict(CMAKE_BUILD_TYPE="Release", BUILD_TESTING="OFF", BPLCGCD_SEARCH_TRACE="OFF",
                           BPLCGCD_SINGLE_LCGCD="ON", QUANTIZATION_DIAGNOSTICS="ON"),
                algorithm=dict(name="BP-LCGCD", channel="standard_depolarizing", schedule="flooding",
                               alpha="5/8", bp_iterations=32, bp_fixed_iterations=False,
                               bp_message_clip=0, singleton_message=50,
                               hsyn="[Hz|Hx]", basis="offline_fixed", delta=8, candidate_limit=1024,
                               score="PRIOR_WEIGHT", post="on_failure", stop="disabled",
                               state_limit=4096, slva_max_candidates=262144, slva_max_bytes=134217728),
                quantization=dict(model="Q-ref", widths_order="CH APP V2C lambda C2V REL",
                                  rounding="floor(x/Delta+0.5)", saturation="symmetric",
                                  path_accumulator="exact_double_integer_codes"),
                sample_ids="seed + frame_id_prefix; separate stopping denominators",
                point_order="descending p; CSV rows sorted ascending p")
source_files = [Path("CMakeLists.txt"), Path("run_quantum_width_batch.sh"), Path(__file__)]
for directory in ("src", "include", "third_party/ldpc/src_cpp"):
    source_files.extend(p for p in Path(directory).rglob("*") if p.is_file())
source_files.extend(Path("assets/quantum") / code / name for code in codes for name in ("hx.txt", "hz.txt"))
settings["source_sha256"] = {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(set(source_files))}
settings["source_revision"] = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
settings["source_dirty"] = subprocess.run(["git", "diff", "--quiet"]).returncode != 0

build.mkdir(parents=True, exist_ok=True)
lock = (build / "run.lock").open("w")
fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
resume = os.environ["RESUME"] == "ON"
if resume:
    snapshot = json.loads((root / "configuration.json").read_text())
    if snapshot["settings"] != settings:
        raise ValueError("Resume configuration/source differs; use the original configuration or a new output directory")
else:
    root.mkdir(parents=True)  # Exclusive: never replace an existing experiment.
    snapshot = dict(settings=settings, started=datetime.now(timezone.utc).isoformat(),
                    reproduce="./run_quantum_width_batch.sh all " + str(root))

sys.stdout = (root / "run.log").open("a", buffering=1)
sys.stderr = sys.stdout
log_lock = threading.Lock()


def log(message):
    with log_lock:
        print(datetime.now().astimezone().isoformat(timespec="seconds"), message, flush=True)


def status(state):
    snapshot.update(status=state, updated=datetime.now(timezone.utc).isoformat(), pid=os.getpid())
    temporary = root / "configuration.json.tmp"
    temporary.write_text(json.dumps(snapshot, ensure_ascii=False, indent=2) + "\n")
    temporary.replace(root / "configuration.json")


def rows_at(path):
    if not path.exists():
        return [], []
    lines = path.read_text().splitlines(keepends=True)
    return [line for line in lines if line.startswith("#")], list(csv.DictReader(line for line in lines if not line.startswith("#")))


def run_command(command, output):
    with output.open("w") as stream:
        completed = subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT)
    if completed.returncode:
        raise RuntimeError(f"Command failed ({completed.returncode}): {command}\n{output.read_text()[-6000:]}")


def simulate(code, curve, binary):
    destination = root / code.removeprefix("surface_") / curve["csv"]
    destination.parent.mkdir(parents=True, exist_ok=True)
    comments, rows = rows_at(destination)
    finished = {float(row["p"]) for row in rows}
    limits = {}
    for line in comments:
        if line.startswith(("# max_frames=", "# point_limits ")):
            values = dict(re.findall(r"(\w+)=(\S+)", line))
            budget = (int(values["max_frames"]), int(values["max_logical_failures"]))
            if "p" in values:
                limits[float(values["p"])] = budget
            else:
                limits.update((float(row["p"]), budget) for row in rows)
    for p in sorted(settings["p_points"], key=float, reverse=True):
        if float(p) in finished:
            continue
        log(f"START {code} {curve['curve']} p={p}")
        with tempfile.TemporaryDirectory(prefix="point_", dir=build) as directory:
            point, output = Path(directory) / "point.csv", Path(directory) / "stdout.log"
            command = [str(binary), "--quantum", f"assets/quantum/{code}/hx.txt", f"assets/quantum/{code}/hz.txt",
                       p, p, "1", str(settings["max_frames"]), str(settings["failure_target"]), str(settings["seed"]), str(point)]
            run_command(command, output)
            point_comments, data = rows_at(point)
            if len(data) != 1 or data[0]["experiment"] != curve["curve"]:
                raise ValueError(f"Unexpected experiment output: {point}")
            row = data[0]
            frames, failures = int(row["frames"]), int(row["failures"])
            expected_stop = "failure_target" if settings["failure_target"] and failures == settings["failure_target"] else "max_limit"
            if (float(row["p"]) != float(p) or row["algorithm"] != "BP-LCGCD" or row["score_mode"] != "PRIOR_WEIGHT"
                    or row["point_stop"] != expected_stop
                    or (expected_stop == "max_limit" and frames != settings["max_frames"])):
                raise ValueError(f"Unexpected simulation counters: {row}")
            # Verify the actual code and compiled configuration, not directory labels.
            metadata = dict(re.findall(r"([\w]+)=([^\s]+)", "".join(point_comments)))
            experiment = next(line for line in point_comments if line.startswith("# experiment="))
            expected = ("bp_iterations=32", "nms_scale=0.625", "delta=8", "candidate_limit=1024", "stop_policy=disabled")
            if (metadata["hx"] != f"assets/quantum/{code}/hx.txt" or metadata["QUANTIZATION_MODE"] != curve["mode"]
                    or (curve["mode"] == "ON" and (metadata["widths"] != curve["widths"] or float(metadata["resolution"]) != float(curve["resolution"])))
                    or not all(item in experiment.split() for item in expected)):
                raise ValueError(f"Simulation metadata differs from requested configuration: {point_comments}")
            if not comments:
                comments = [f"# code={code}\n", f"# p_points={' '.join(settings['p_points'])}\n",
                            f"# full_configuration={root / 'configuration.json'}\n"] + [line for line in point_comments if not line.startswith("# p_start=")]
            rows.append(row)
            limits[float(p)] = (settings["max_frames"], settings["failure_target"])
            temporary = destination.with_suffix(".tmp")
            with temporary.open("w", newline="") as stream:
                for line in comments:
                    if line.startswith("# max_frames="):
                        stream.write(f"# seed={settings['seed']}\n")
                    elif not line.startswith("# point_limits "):
                        stream.write(line)
                for saved in sorted(rows, key=lambda r: float(r["p"])):
                    frame_cap, target = limits[float(saved["p"])]
                    stream.write(f"# point_limits p={saved['p']} max_frames={frame_cap} max_logical_failures={target}\n")
                writer = csv.DictWriter(stream, fieldnames=list(row))
                writer.writeheader()
                writer.writerows(sorted(rows, key=lambda r: float(r["p"])))
            temporary.replace(destination)
            log(f"POINT {code} {curve['curve']} p={p} frames={frames} failures={failures} stop={row['point_stop']} "
                f"resource_stops={row['resource_stops']} syndrome_mismatch={row['syndrome_mismatch_frames']}")
    return code, curve


curves = [dict(curve="float", mode="OFF", widths="8;9;8;8;7;8", resolution="0.8", csv="float.csv")]
for group in groups:
    for delta in settings["deltas"]:
        name = "q_" + "_".join(map(str, group["widths"])) + "_d" + delta
        curves.append(dict(curve=name, mode="ON", widths=";".join(map(str, group["widths"])), resolution=delta,
                           csv=group["name"] + "/" + name + ".csv"))
snapshot["expected_curves"] = len(curves) * len(codes)
snapshot["expected_points"] = snapshot["expected_curves"] * len(settings["p_points"])
known = {}
for code in codes:
    directory = root / code.removeprefix("surface_")
    directory.mkdir(exist_ok=True)
    manifest = directory / "manifest.csv"
    if not resume:
        with manifest.open("x", newline="") as stream:
            csv.DictWriter(stream, fieldnames=list(curves[0])).writeheader()
    with manifest.open() as stream:
        known[code] = {row["curve"] for row in csv.DictReader(stream)}

status("running")
log(f"RUN pid={os.getpid()} curves={snapshot['expected_curves']} points={snapshot['expected_points']} parallel={settings['parallel']} resume={resume}")
failures = []
futures = []
try:
    with ThreadPoolExecutor(max_workers=settings["parallel"]) as pool:
        for curve in curves:
            remaining = [code for code in codes if curve["curve"] not in known[code]]
            if not remaining:
                continue
            binary = build / "bin" / curve["curve"]
            # Rebuild on resume as well: no assumption about cached executable contents.
            log(f"BUILD {curve['curve']} mode={curve['mode']}")
            command = ["cmake", "-S", ".", "-B", str(build / "cmake")]
            command += [f"-D{k}={v}" for k, v in settings["cmake"].items()]
            command += [f"-DQUANTIZATION_MODE={curve['mode']}", f"-DQUANTIZATION_BITS={curve['widths']}", f"-DRESOLUTION={curve['resolution']}"]
            run_command(command, build / "build.log")
            run_command(["cmake", "--build", str(build / "cmake"), "--clean-first", "--target", "bp_lcgcd", "-j", str(settings["build_jobs"])], build / "build.log")
            binary.parent.mkdir(exist_ok=True)
            shutil.copy2(build / "cmake" / "bp_lcgcd", binary)
            for code in remaining:
                futures.append(pool.submit(simulate, code, curve, binary))
        for future in as_completed(futures):
            try:
                code, curve = future.result()
                with (root / code.removeprefix("surface_") / "manifest.csv").open("a", newline="") as stream:
                    csv.DictWriter(stream, fieldnames=list(curve)).writerow(curve)
                log(f"CURVE {code} {curve['curve']} complete")
            except Exception as error:
                failures.append(str(error))
                log(f"ERROR {error}")
except Exception as error:
    failures.append(str(error))
    log(f"ERROR {error}")
snapshot["completed_curves"] = sum(sum(1 for _ in csv.DictReader((root / code.removeprefix("surface_") / "manifest.csv").open())) for code in codes)
snapshot["error_count"] = len(failures)
status("failed" if failures else "complete")
log("FAILED; RESUME=ON reuses completed points" if failures else "COMPLETE all requested simulations; manifests ready")
sys.exit(bool(failures))
