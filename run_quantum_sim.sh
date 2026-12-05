#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"

# Global parameters. Edit experiments[] in src/apps/main.c for decoder curves.
# Default: NMS, single-alpha LC-GCD, and L=16/Top-8 LC-GCD; paper budget 1024.
EXECUTABLE=${EXECUTABLE:-./build/phase2/bp_lcgcd}
CODE=${1:-surface_d9}
OUTPUT_DIR=${2:-results/quantum/manual/$CODE}
# Edit the physical-error points here. Each point uses the existing single-p CLI.
P_POINTS=(0.001 0.01 0.03 0.06 0.1 0.16 0.24 0.31622776601683794)
MAX_FRAMES=${MAX_FRAMES:-100000} # 0 removes the frame cap.
MAX_LOGICAL_FAILURES=${MAX_LOGICAL_FAILURES:-50}
SEED=${SEED:-2026}
case "$CODE" in
    A2|A3|B2|surface_d3|surface_d5|surface_d7|surface_d9) ;;
    *) echo 'Usage: ./run_quantum_sim.sh [surface_d3|surface_d5|surface_d7|surface_d9|A2|A3|B2] [output-directory]' >&2; exit 2 ;;
esac
HX=assets/quantum/$CODE/hx.txt
HZ=assets/quantum/$CODE/hz.txt
OUTPUT=$OUTPUT_DIR/result.csv
LOG=$OUTPUT_DIR/run.log
STDOUT_LOG=$OUTPUT_DIR/stdout.log

if [[ ! -x "$EXECUTABLE" ]]; then
    echo 'Build first: cmake -S . -B build/phase2 -DCMAKE_BUILD_TYPE=Release && cmake --build build/phase2 -j 4' >&2
    exit 2
fi
mkdir -p -- "$OUTPUT_DIR"
if [[ -e "$OUTPUT" || -e "$LOG" || -e "$STDOUT_LOG" ]]; then
    echo "Output already exists in $OUTPUT_DIR; choose a new directory." >&2
    exit 2
fi
printf 'start=%s\ncode=%s\nexecutable=%s\np_points=%s\nmax_frames=%s failure_target=%s seed=%s stopping=per_experiment\n' \
    "$(date --iso-8601=seconds)" "$CODE" "$EXECUTABLE" "${P_POINTS[*]}" \
    "$MAX_FRAMES" "$MAX_LOGICAL_FAILURES" "$SEED" > "$LOG"
printf '# combined_point_files=true\n# p_points=%s\n' "${P_POINTS[*]}" > "$OUTPUT"
echo "Running $CODE: $OUTPUT (progress: $LOG)" >&2
# Teaching trace is OFF in normal builds; stderr keeps short point summaries.
exit_code=0
for point_index in "${!P_POINTS[@]}"; do
    p=${P_POINTS[$point_index]}
    point_dir=$OUTPUT_DIR/p$p
    mkdir -p -- "$point_dir"
    echo "p=$p start" >> "$LOG"
    if "$EXECUTABLE" --quantum "$HX" "$HZ" "$p" "$p" 1 \
        "$MAX_FRAMES" "$MAX_LOGICAL_FAILURES" "$SEED" "$point_dir/result.csv" \
        2>> "$LOG" >> "$STDOUT_LOG"; then
        if (( point_index == 0 )); then
            sed '/^# p_start=/d' "$point_dir/result.csv" >> "$OUTPUT"
        else
            sed '/^#/d; /^p,/d' "$point_dir/result.csv" >> "$OUTPUT"
        fi
    else
        exit_code=$?
        break
    fi
done
printf 'finish=%s\nexit_code=%s\n' "$(date --iso-8601=seconds)" "$exit_code" >> "$LOG"
echo "Finished $CODE: exit=$exit_code, $OUTPUT" >&2
exit "$exit_code"
