#!/usr/bin/env bash
set -euo pipefail
src=$(realpath "$1");out=$(realpath -m "$2");opt=${3:-O2};test ! -e "$out";mkdir -p "$out"
flags=(-std=c++20 "-$opt" -pthread -Wall -Wextra -I"$src/include" -I"$src/tests")
files=("$src/src/fvm/capacity_weighted_cell_transfer_3d.cpp" "$src/src/fvm/conservative_cell_transfer_3d.cpp" "$src/src/fvm/steady_heat_3d.cpp" "$src/src/linalg/conjugate_gradient.cpp" "$src/src/linalg/csr_matrix.cpp" "$src/src/linalg/csr_parallel_matvec.cpp" "$src/src/linalg/ic0_apply_dispatch.cpp" "$src/src/linalg/incomplete_cholesky.cpp")
for f in "${files[@]}";do "${CXX:-c++}" "${flags[@]}" -c "$f" -o "$out/$(basename "$f" .cpp).o";done
ar rcs "$out/core.a" "$out"/*.o
"${CXX:-c++}" "${flags[@]}" "$src/tests/test_main.cpp" "$src/tests/test_fvm_conservative_transfer_3d.cpp" "$src/tests/test_fvm_capacity_weighted_transfer_3d.cpp" "$out/core.a" -o "$out/tests"
"$out/tests"
"${CXX:-c++}" "${flags[@]}" "$src/verification/experiments/capacity_weighted_transfer_3d/driver.cpp" "$out/core.a" -o "$out/driver"
"$out/driver" "$out/raw"
python "$src/verification/experiments/capacity_weighted_transfer_3d/oracle.py" "$out/raw"
