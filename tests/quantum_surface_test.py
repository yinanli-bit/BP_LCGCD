"""Generate disposable planar fixtures and exercise real BP/LC/Multi-alpha budgets."""
from pathlib import Path
import subprocess
import sys

exe, root, output = map(Path, sys.argv[1:4])
sys.dont_write_bytecode = True
sys.path.insert(0, str(root / "tools"))
import generate_qldpc as codes

for name in codes.SURFACE_CODES:
    hx, hz = codes.build_code(name)
    codes.verify(name, hx, hz)
    directory = output / name
    codes.save_stabilizers(directory, hx, hz)
    subprocess.run([str(exe), str(directory / "hx.txt"), str(directory / "hz.txt"), "262144"], check=True)
