#!/usr/bin/env bash
set -euo pipefail
src=$(realpath "$1");out=$(realpath -m "$2");opt=${3:-O2};test ! -e "$out";mkdir -p "$out"
flags=(-std=c++20 "-$opt" -Wall -Wextra -fno-fast-math -ffp-contract=off -I"$src/include" -I"$src/tests")
for f in passive_graph_kron passive_graph_nonlinear passive_graph_nonlinear_schedule nonlinear_graph_time_residual affine_residual_envelope certified_affine_envelope certified_nonlinear_time_residual;do "${CXX:-c++}" "${flags[@]}" -c "$src/src/linalg/$f.cpp" -o "$out/$f.o";done
ar rcs "$out/core.a" "$out"/*.o
"${CXX:-c++}" "${flags[@]}" "$src/tests/test_main.cpp" "$src/tests/test_nonlinear_graph_time_residual.cpp" "$src/tests/test_affine_residual_envelope.cpp" "$src/tests/test_certified_affine_envelope.cpp" "$src/tests/test_certified_nonlinear_time_residual.cpp" "$out/core.a" -o "$out/tests"
"$out/tests"
"${CXX:-c++}" "${flags[@]}" "$src/verification/experiments/certified_nonlinear_time_residual/driver.cpp" "$out/core.a" -o "$out/driver"
"$out/driver" "$out/raw"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python "$src/verification/experiments/nonlinear_graph_time_residual/oracle.py" "$out/raw"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python "$src/verification/experiments/certified_nonlinear_time_residual/oracle.py" "$out/raw"
