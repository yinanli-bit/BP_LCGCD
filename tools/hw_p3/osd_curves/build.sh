#!/usr/bin/env bash
# Build the floating diagnostic in isolation from the production targets.
set -eu
B=${1:-build/p3}
A=tools/hw_p3/osd_curves
c++ -std=c++17 -O3 -Wall -Wextra -Wpedantic -DNDEBUG -Iinclude -I"$B/generated" \
    -isystem third_party/ldpc/src_cpp "$A/simulate.cpp" \
    -L"$B" -lbplcgcd_osd -lbplcgcd_quantum -lbplcgcd_search -lbplcgcd_gf2 -lm -o "$B/p3_osd_reference"
