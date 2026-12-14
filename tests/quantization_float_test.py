"""Compare the current public floating path to a pre-change trace, byte for byte."""
from pathlib import Path
import subprocess
import sys

probe, root, reference = sys.argv[1:]
root = Path(root)
actual = subprocess.check_output([probe, str(root / "assets/quantum/five_qubit_hx.txt"),
    str(root / "assets/quantum/five_qubit_hz.txt"), str(root / "assets/quantum/surface_d5/hx.txt"),
    str(root / "assets/quantum/surface_d5/hz.txt")])
assert actual == Path(reference).read_bytes(), "Floating messages/candidate sequence/recovery changed"
print(f"Original float trace: {len(actual)} bytes identical")
