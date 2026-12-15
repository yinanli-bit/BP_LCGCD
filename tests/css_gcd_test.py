"""Independent temporary fixtures, quotient/distance proofs and compiled search checks."""

import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools/hw_p2g"))
import codes

with TemporaryDirectory() as tmp:
    root = Path(tmp)
    result = codes.prepare(root, True)
    assert len(result["gross"]["lx"]) == 12
    subprocess.run([sys.argv[1], *[root / c for c in codes.CODES]], check=True)
