"""Generate temporary fixtures, including distances 11 and 13."""

import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import generate_qldpc as codes

with TemporaryDirectory() as tmp:
    paths = []
    for d in (3, 5, 7, 9, 11, 13):
        name = f"surface_d{d}"
        hx, hz = codes.build_code(name)
        print(name, hx.cols, codes.verify(name, hx, hz), flush=True)
        paths.append(Path(tmp) / name)
        codes.save_stabilizers(paths[-1], hx, hz)
    subprocess.run([sys.argv[1], *paths], check=True)
