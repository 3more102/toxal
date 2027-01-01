#!/usr/bin/env bash
set -euo pipefail
src=$(realpath "${1:?checkout}")
out=$(realpath -m "${2:?new output}")
mode="${3:-O2}"
mkdir -p "$out"
here=$(dirname "$(realpath "$0")")
for f in src/linalg/{conjugate_gradient,csr_matrix,csr_parallel_matvec,ic0_apply_dispatch,incomplete_cholesky}.cpp src/fvm/steady_heat_3d.cpp;do
 g++ -std=c++20 "-$mode" -pthread -I"$src/include" -c "$src/$f" -o "$out/$(basename "$f" .cpp).o"
done
ar rcs "$out/native.a" "$out"/*.o
g++ -std=c++20 "-$mode" -pthread -I"$src/include" "$here/driver.cpp" "$out/native.a" -o "$out/driver"
"$out/driver" "$out/raw"
python "$here/oracle.py" "$out/raw"
g++ -std=c++20 "-$mode" -pthread -I"$src/include" -I"$src/tests" "$src/tests/test_main.cpp" "$src/tests/test_fvm_transient_heat_3d.cpp" "$out/native.a" -o "$out/regression"
"$out/regression"
