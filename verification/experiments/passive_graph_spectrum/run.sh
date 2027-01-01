#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/../../.."
out=${1:?output directory}; mkdir -p "$out"
opt=${OPT:--O2}
c++ -std=c++20 "$opt" -Wall -Wextra -Wpedantic -ffp-contract=off -Iinclude -Itests src/linalg/passive_graph_spectrum.cpp tests/test_main.cpp tests/test_passive_graph_spectrum.cpp -o "$out/test"
"$out/test" | tee "$out/native.log"
c++ -std=c++20 "$opt" -ffp-contract=off -Iinclude src/linalg/passive_graph_spectrum.cpp verification/experiments/passive_graph_spectrum/driver.cpp -o "$out/driver"
"$out/driver" > "$out/science.csv"
python verification/experiments/passive_graph_spectrum/verify.py "$out/science.csv" | tee "$out/oracle.log"
