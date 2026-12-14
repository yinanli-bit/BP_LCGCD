#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"

# Single-alpha BP-LCGCD only. Edit here, or override these values in the shell.
QUANTIZATION_MODE=${QUANTIZATION_MODE:-ON}
W_BITS=${W_BITS:-"3 5 5 5 4 5"}       # CH APP V2C lambda C2V REL
# W_APP >= W_V2C >= W_CH
# W_LAMBDA >= W_C2V 
# W_REL 暂时没有约束关系

DELTAS=${DELTAS:-"0.25 0.5 0.8 1.25 2.0"}
P_POINTS=${P_POINTS:-"0.01 0.03 0.06 0.10 0.16"}
MAX_FRAMES=${MAX_FRAMES:-100000}          # Small default smoke, not calibration evidence.
MAX_LOGICAL_FAILURES=${MAX_LOGICAL_FAILURES:-50}
SEED=${SEED:-2026}
INCLUDE_FLOAT=${INCLUDE_FLOAT:-ON}
QUANTIZATION_DIAGNOSTICS=${QUANTIZATION_DIAGNOSTICS:-ON}
BUILD_JOBS=${BUILD_JOBS:-4}
CODE=${1:-surface_d5}
OUTPUT_DIR=${2:-results/quantum/stage3/$CODE/$(date +%Y%m%d_%H%M%S)}
read -r -a widths <<< "$W_BITS"
read -r -a deltas <<< "$DELTAS"
read -r -a points <<< "$P_POINTS"
width_config=$(IFS=';'; echo "${widths[*]}")
width_tag=$(IFS='_'; echo "${widths[*]}")
case "$QUANTIZATION_MODE" in ON|OFF) ;; *) echo 'QUANTIZATION_MODE must be ON or OFF' >&2; exit 2;; esac
mkdir -p -- "$(dirname -- "$OUTPUT_DIR")"
mkdir -- "$OUTPUT_DIR" # Exclusive destination: existing runs are never replaced.
printf 'curve,mode,widths,resolution,csv\n' > "$OUTPUT_DIR/manifest.csv"

run_configuration() {
    local mode=$1 step=$2 name=float
    if [[ $mode == ON ]]; then name=q_${width_tag}_d$step; fi
    local build=build/quantization/${name}_diag${QUANTIZATION_DIAGNOSTICS}
    local output=$OUTPUT_DIR/$name
    mkdir -- "$output"
    echo "Build $name ($mode)" >&2
    cmake -S . -B "$build" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF \
        -DBPLCGCD_SEARCH_TRACE=OFF -DBPLCGCD_SINGLE_LCGCD=ON \
        -DQUANTIZATION_MODE="$mode" -DQUANTIZATION_BITS="$width_config" \
        -DRESOLUTION="$step" -DQUANTIZATION_DIAGNOSTICS="$QUANTIZATION_DIAGNOSTICS" \
        > "$output/build.log" 2>&1
    cmake --build "$build" -j "$BUILD_JOBS" >> "$output/build.log" 2>&1
    printf 'start=%s\ncode=%s\np_points=%s\n' "$(date --iso-8601=seconds)" "$CODE" "$P_POINTS" > "$output/run.log"
    printf '# combined_point_files=true\n# code=%s\n# p_points=%s\n' "$CODE" "$P_POINTS" > "$output/result.csv"
    for index in "${!points[@]}"; do
        local p=${points[$index]} point_output=$output/point_$index.csv
        echo "$name: p=$p" >&2
        "$build/bp_lcgcd" --quantum "assets/quantum/$CODE/hx.txt" "assets/quantum/$CODE/hz.txt" \
            "$p" "$p" 1 "$MAX_FRAMES" "$MAX_LOGICAL_FAILURES" "$SEED" "$point_output" \
            >> "$output/stdout.log" 2>> "$output/run.log"
        if (( index==0 )); then
            sed '/^# p_start=/d' "$point_output" >> "$output/result.csv"
        else
            sed '/^#/d; /^p,/d' "$point_output" >> "$output/result.csv"
        fi
    done
    printf 'finish=%s\n' "$(date --iso-8601=seconds)" >> "$output/run.log"
    printf '%s,%s,%s,%s,%s/result.csv\n' "$name" "$mode" "$width_config" "$step" "$name" >> "$OUTPUT_DIR/manifest.csv"
}

if [[ $QUANTIZATION_MODE == OFF ]]; then
    run_configuration OFF 0.8
else
    if [[ $INCLUDE_FLOAT == ON ]]; then run_configuration OFF 0.8; fi
    for step in "${deltas[@]}"; do run_configuration ON "$step"; done
fi
echo "Completed: $OUTPUT_DIR/manifest.csv" >&2
