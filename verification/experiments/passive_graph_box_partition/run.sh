#!/bin/bash
set -euo pipefail
src=$(realpath "$1");out=$(realpath -m "$2");opt=${3:-O2};mkdir -p "$out"
for f in passive_graph_kron passive_graph_sensitivity passive_graph_box passive_graph_box_partition;do g++ -std=c++20 -"$opt" -Wall -Wextra -I"$src/include" -c "$src/src/linalg/$f.cpp" -o "$out/$f.o";done
g++ -std=c++20 -"$opt" -I"$src/include" -I"$src/tests" "$src/tests/test_main.cpp" "$src/tests/test_passive_graph_kron.cpp" "$src/tests/test_passive_graph_sensitivity.cpp" "$src/tests/test_passive_graph_box.cpp" "$src/tests/test_passive_graph_box_partition.cpp" "$out/"*.o -o "$out/tests"
"$out/tests"
g++ -std=c++20 -"$opt" -I"$src/include" "$src/verification/experiments/passive_graph_box_partition/driver.cpp" "$out/"*.o -o "$out/driver"
"$out/driver" >"$out/results.csv"
OPENBLAS_NUM_THREADS=1 python "$src/verification/experiments/passive_graph_box_partition/oracle.py" "$out/results.csv"
