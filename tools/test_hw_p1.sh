#!/usr/bin/env bash
# Run from the repository root. Use a fresh build tree for each mode.
set -eu
dest=${1:?provide evidence directory}
mode=${2:?release, sanitize, sanitize-o1 or quantized}
build="build/hwp1-test-$mode"
args=(-DCMAKE_BUILD_TYPE=Release "-DPython3_EXECUTABLE=$(command -v python3)" -DQUANTIZATION_MODE=OFF)
case $mode in
 release) ;;
 sanitize|sanitize-o1)
   flags='-fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -fno-pie'
   args+=(-DCMAKE_BUILD_TYPE=Debug "-DCMAKE_C_FLAGS=$flags" "-DCMAKE_CXX_FLAGS=$flags" -DCMAKE_EXE_LINKER_FLAGS=-no-pie)
   if [[ $mode == sanitize-o1 ]]; then args+=(-DCMAKE_C_FLAGS_DEBUG="-g -O1" -DCMAKE_CXX_FLAGS_DEBUG="-g -O1"); fi
   export ASAN_OPTIONS=detect_leaks=1:halt_on_error=1
   export UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1
   ;;
 quantized) args+=(-DQUANTIZATION_MODE=ON) ;;
 *) exit 2 ;;
esac
mkdir -p "$dest"
set -C
(
  trap 'echo status=$?' EXIT
  set -x
  cmake -S . -B "$build" "${args[@]}"
  cmake --build "$build" --clean-first -j6
  ctest --test-dir "$build" --output-on-failure -j4
  ctest --test-dir "$build" -R '^quantum_(decoder|exact|exact_sim_cli)$' -V
  nm "$build/quantum_exact_test" | grep -E 'systematize|qbp_decode|tep_generator_init_exact'
  if nm "$build/quantum_exact_test" | grep -Ei 'slva|trellis|viterbi|local_constraint|quantum_multi_alpha|quantum_lcgcd'; then
    exit 1
  fi
  echo 'Exact standalone test binary contains no forbidden path symbols.'
) >"$dest/$mode.log" 2>&1
