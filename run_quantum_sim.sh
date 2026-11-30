#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"

# Global parameters. Edit experiments[] in src/apps/main.c for decoder curves.
# Default: shared QNMS (up to 32 rounds), qOSD-10 (fixed 1024), LC-GCD (limit 128).
EXECUTABLE=${EXECUTABLE:-./build/quantum/bp_lcgcd}
CODE=${1:-A2}
OUTPUT_DIR=${2:-results/quantum/manual/$CODE}
P_START=0.02
P_STOP=0.12
P_STEP=0.02
MAX_FRAMES=1000
MAX_LOGICAL_FAILURES=100
SEED=2026
case "$CODE" in
    A2|A3|B2) ;;
    *) echo 'Usage: ./run_quantum_sim.sh [A2|A3|B2] [output-directory]' >&2; exit 2 ;;
esac
HX=assets/quantum/$CODE/hx.txt
HZ=assets/quantum/$CODE/hz.txt
OUTPUT=$OUTPUT_DIR/result.csv
LOG=$OUTPUT_DIR/run.log
STDOUT_LOG=$OUTPUT_DIR/stdout.log.xz

if [[ ! -x "$EXECUTABLE" ]]; then
    echo 'Build first: cmake -S . -B build/quantum -DCMAKE_BUILD_TYPE=Release && cmake --build build/quantum -j 4' >&2
    exit 2
fi
mkdir -p -- "$OUTPUT_DIR"
if [[ -e "$OUTPUT" || -e "$LOG" || -e "$STDOUT_LOG" ]]; then
    echo "Output already exists in $OUTPUT_DIR; choose a new directory." >&2
    exit 2
fi
printf 'start=%s\ncode=%s\nexecutable=%s\np=%s:%s:%s max_frames=%s failure_target=%s seed=%s\n' \
    "$(date --iso-8601=seconds)" "$CODE" "$EXECUTABLE" "$P_START" "$P_STEP" "$P_STOP" \
    "$MAX_FRAMES" "$MAX_LOGICAL_FAILURES" "$SEED" > "$LOG"
echo "Running $CODE: $OUTPUT (progress: $LOG)" >&2
# Teaching trace is OFF in normal builds; stderr keeps short point summaries.
set +e
"$EXECUTABLE" --quantum "$HX" "$HZ" "$P_START" "$P_STOP" "$P_STEP" \
    "$MAX_FRAMES" "$MAX_LOGICAL_FAILURES" "$SEED" "$OUTPUT" 2>> "$LOG" | xz -T2 -3 > "$STDOUT_LOG"
pipeline_status=("${PIPESTATUS[@]}")
set -e
exit_code=${pipeline_status[0]}
if (( exit_code == 0 && pipeline_status[1] != 0 )); then exit_code=${pipeline_status[1]}; fi
if (( exit_code == 0 )) && { [[ ! -s "$OUTPUT" ]] || ! awk '!/^#/ && NF {n++} END {exit n<2}' "$OUTPUT"; }; then
    echo 'CSV missing or contains no result rows.' >> "$LOG"
    exit_code=4
fi
printf 'finish=%s\nexit_code=%s\n' "$(date --iso-8601=seconds)" "$exit_code" >> "$LOG"
echo "Finished $CODE: exit=$exit_code, $OUTPUT" >&2
exit "$exit_code"
