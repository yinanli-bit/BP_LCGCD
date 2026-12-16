"""Use P2G constructors and certificates with the additional distance points."""

import sys
import json
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hw_p2g import codes

ALL = tuple(x + str(d) for x in "ur" for d in range(5, 16, 2)) + ("gross",)


def prepare(path, proof=False):
    codes.CODES = ALL
    codes.q.SURFACE_CODES["surface_d15"] = 15
    return codes.prepare(path, proof)


if __name__ == "__main__":
    data = prepare(Path(sys.argv[1]), len(sys.argv) > 2)
    if len(sys.argv) > 2:
        with open(sys.argv[2], "x") as f:
            json.dump(data, f, indent=2)
