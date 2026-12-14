"""Run the real main.c entry; check full-chain counts and stopping/metadata."""
import csv
from pathlib import Path
import re
import subprocess
import sys
import tempfile

binary, root, mode, widths, resolution, diagnostics = sys.argv[1:]
root = Path(root)
with tempfile.TemporaryDirectory() as directory:
    for failures in (0, 1):
        path = Path(directory) / f"target{failures}.csv"
        p = ".3" if failures else ".16"
        command = [binary, "--quantum", str(root / "assets/quantum/surface_d5/hx.txt"),
                   str(root / "assets/quantum/surface_d5/hz.txt"), p, p, "1", "4",
                   str(failures), "2026", str(path)]
        run = subprocess.run(command, capture_output=True, text=True)
        assert run.returncode == 0, run.stderr
        lines = path.read_text().splitlines()
        rows = list(csv.DictReader(line for line in lines if not line.startswith("#")))
        assert len(rows) == 1
        row = rows[0]
        metadata = dict(re.findall(r"(\w+)=([^\s]+)", "\n".join(line for line in lines if line.startswith("#"))))
        algorithm = dict(re.findall(r"(\w+)=([^\s]+)", next(line for line in lines if line.startswith("# experiment="))))
        frames, errors = int(row["frames"]), int(row["failures"])
        assert (frames == 4 if failures == 0 else (errors == 1 or frames == 4))
        if failures and mode == "ON":
            assert errors == 1 and row["point_stop"] == "failure_target"
        assert row["point_stop"] == ("failure_target" if failures and errors == 1 else "max_limit")
        assert float(row["ler"]) == errors / frames
        assert row["algorithm"] == "BP-LCGCD" and row["score_mode"] == "PRIOR_WEIGHT"
        assert int(row["program_bp_calls"]) == frames
        assert int(row["post_candidates"]) == 1024 * int(row["post_invocations"])
        assert int(row["resource_stops"]) == int(row["syndrome_mismatch_frames"]) == 0
        assert metadata["QUANTIZATION_MODE"] == mode
        assert algorithm["bp_iterations"] == "32" and algorithm["nms_scale"] == "0.625"
        assert metadata["delta"] == "8" and metadata["candidate_limit"] == "1024"
        assert metadata["stop_policy"] == "disabled" and metadata["seed"] == "2026"
        assert "source_revision" in metadata
        if mode == "ON":
            assert metadata["widths"] == widths and float(metadata["resolution"]) == float(resolution)
            assert metadata["model"] == "Q-ref" and "floor(x/Delta+0.5)" in metadata["rounding"]
            assert row["experiment"].startswith("q_")
            if diagnostics == "ON":
                n, edges, iters, lc = 41, 144, int(row["bp_iterations"]), int(row["post_invocations"])
                expected = dict(ch=3*n*frames, app=3*n*iters, v2c=3*edges*iters,
                                lambda_=edges*iters, c2v=edges*iters, rel=2*n*lc)
                for kind, count in expected.items():
                    kind = kind.rstrip("_")
                    assert int(row[f"quant_{kind}"]) == count, (kind, row)
                    assert 0 <= int(row[f"saturated_{kind}"]) <= count
                    assert 0 <= int(row[f"zero_{kind}"]) <= count
                assert lc > 0, "Fixture must visit LC and REL quantization"
            else:
                assert all(int(value) == 0 for key, value in row.items()
                           if key.startswith(("quant_", "saturated_", "zero_")))
        else:
            assert row["experiment"] == "float"
            assert not any(key.startswith("quant_") for key in row)
        original = path.read_bytes()
        assert subprocess.run(command, capture_output=True).returncode == 4
        assert path.read_bytes() == original
print("Quantization CLI: actual frames, budgets, all six sites, metadata and exclusive output passed")
