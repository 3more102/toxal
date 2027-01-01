#!/usr/bin/env bash
set -euo pipefail
src=$(realpath "$1");out=$(realpath -m "$2");opt=${3:-O2};test ! -e "$out";mkdir -p "$out"
flags=(-std=c++20 "-$opt" -Wall -Wextra -fno-fast-math -ffp-contract=off -I"$src/include" -I"$src/tests")
for f in passive_graph_kron passive_graph_nonlinear passive_graph_nonlinear_box passive_graph_nonlinear_tightening passive_graph_source_response;do "${CXX:-c++}" "${flags[@]}" -c "$src/src/linalg/$f.cpp" -o "$out/$f.o";done
ar rcs "$out/core.a" "$out"/*.o
"${CXX:-c++}" "${flags[@]}" "$src/tests/test_main.cpp" "$src/tests/test_passive_graph_kron.cpp" "$src/tests/test_passive_graph_nonlinear.cpp" "$src/tests/test_passive_graph_nonlinear_box.cpp" "$src/tests/test_passive_graph_nonlinear_tightening.cpp" "$src/tests/test_passive_graph_source_response.cpp" "$out/core.a" -o "$out/tests"
"$out/tests"
"${CXX:-c++}" "${flags[@]}" "$src/verification/experiments/passive_graph_source_response/driver.cpp" "$out/core.a" -o "$out/driver"
"$out/driver" "$out/raw"
python "$src/verification/experiments/passive_graph_source_response/oracle.py" "$out/raw"
