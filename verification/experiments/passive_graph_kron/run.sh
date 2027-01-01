#!/bin/bash
set -euo pipefail
src=$(realpath "$1");out=$(realpath -m "$2");opt=${3:-O2};mkdir -p "$out"
g++ -std=c++20 -"$opt" -Wall -Wextra -I"$src/include" -c "$src/src/linalg/passive_graph_kron.cpp" -o "$out/kron.o"
g++ -std=c++20 -"$opt" -I"$src/include" -I"$src/tests" "$src/tests/test_main.cpp" "$src/tests/test_passive_graph_kron.cpp" "$out/kron.o" -o "$out/tests"
"$out/tests"
g++ -std=c++20 -"$opt" -I"$src/include" "$src/verification/experiments/passive_graph_kron/driver.cpp" "$out/kron.o" -o "$out/driver"
"$out/driver" >"$out/results.csv"
OPENBLAS_NUM_THREADS=1 python "$src/verification/experiments/passive_graph_kron/oracle.py" "$out/results.csv"
