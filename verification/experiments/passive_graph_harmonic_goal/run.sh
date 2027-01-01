#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/../../.."
out=${1:?output directory};mkdir -p "$out"
opt=${OPT:--O2};sources=(src/linalg/passive_graph_harmonic_goal.cpp src/linalg/passive_graph_harmonic.cpp src/linalg/passive_graph_relaxation.cpp src/linalg/passive_graph_kron.cpp)
c++ -std=c++20 "$opt" -Wall -Wextra -Wpedantic -ffp-contract=off -Iinclude -Itests "${sources[@]}" tests/test_main.cpp tests/test_passive_graph_harmonic_goal.cpp -o "$out/test"
"$out/test" | tee "$out/native.log"
c++ -std=c++20 "$opt" -ffp-contract=off -Iinclude "${sources[@]}" verification/experiments/passive_graph_harmonic_goal/driver.cpp -o "$out/driver"
"$out/driver" > "$out/science.csv"
python verification/experiments/passive_graph_harmonic_goal/verify.py "$out/science.csv" | tee "$out/oracle.log"
