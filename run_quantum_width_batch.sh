#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"

# Same ten schemes for every code. Order: CH APP V2C lambda C2V REL.
# Groups 04--10 change one width relative to 03_compact.
CASES=(
    '01_wide|8 9 8 8 7 8'
    '02_balanced|6 7 6 6 5 6'
    '03_compact|5 6 5 5 4 5'
    '04_ch4|4 6 5 5 4 5'
    '05_app5|5 5 5 5 4 5'
    '06_v2c6|5 6 6 5 4 5'
    '07_lambda4|5 6 5 4 4 5'
    '08_c2v3|5 6 5 5 3 5'
    '09_rel4|5 6 5 5 4 4'
    '10_rel2|5 6 5 5 4 2'
)
export WIDTH_CASES=${WIDTH_CASES:-$(printf '%s\n' "${CASES[@]}")}
export DELTAS=${DELTAS:-"0.25 0.5 0.8 1.25 2.0"}
export P_POINTS=${P_POINTS:-"0.01 0.03 0.06 0.10 0.16 0.24"}
export MAX_FRAMES=${MAX_FRAMES:-100000}
export MAX_LOGICAL_FAILURES=${MAX_LOGICAL_FAILURES:-50}
export SEED=${SEED:-2026}
export BUILD_JOBS=${BUILD_JOBS:-2}
export PARALLEL=${PARALLEL:-8}          # Independent CPU processes; algorithm is unchanged.
export BUILD_DIR=${BUILD_DIR:-build/stage3-run}
export RESUME=${RESUME:-OFF}           # ON reuses completed p points; config must match.
export CODES=${CODES:-"surface_d5 surface_d7 surface_d9"}
if [[ ${1:-all} != all ]]; then export CODES=$1; fi
OUTPUT_DIR=${2:-results/quantum/stage3/run}

# One float baseline per code, no plots/traces, one combined CSV per curve.
# New runs require an unused directory. Resume: RESUME=ON ./run_quantum_width_batch.sh
exec "${PYTHON:-python3}" tools/run_quantum_width_batch.py "$OUTPUT_DIR"
