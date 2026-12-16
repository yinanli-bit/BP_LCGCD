"""Isolated distance fixtures for the three P3 widths."""

import sys
import subprocess
from tempfile import TemporaryDirectory
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools/hw_p3"))
from run import width
from matrices import prepare

with TemporaryDirectory() as folder:
    root = Path(folder)
    cert = prepare(root, True)
    for w, exe in zip((192, 320, 448), sys.argv[1:], strict=True):
        subprocess.run([exe, *(root / c for c in cert if width(c) == w)], check=True)
