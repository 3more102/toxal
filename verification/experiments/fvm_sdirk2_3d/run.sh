#!/bin/bash
set -euo pipefail
here="$(cd "$(dirname "$0")";pwd)";src="$(realpath "$1")";out="$(realpath -m "$2")";opt="$3";mkdir -p "$out"
for f in linalg/csr_matrix linalg/csr_parallel_matvec linalg/conjugate_gradient linalg/incomplete_cholesky linalg/ic0_apply_dispatch fvm/steady_heat_3d; do
 g++ -std=c++20 -"$opt" -pthread -I"$src/include" -c "$src/src/$f.cpp" -o "$out/${f##*/}.o"
done
ar rcs "$out/native.a" "$out/"*.o
g++ -std=c++20 -"$opt" -pthread -I"$src/include" -I"$src/tests" "$src/tests/test_main.cpp" "$src/tests/test_fvm_sdirk2_heat_3d.cpp" "$src/tests/test_fvm_transient_heat_3d.cpp" "$out/native.a" -o "$out/native-tests"
"$out/native-tests"
g++ -std=c++20 -"$opt" -pthread -I"$src/include" "$here/driver.cpp" "$out/native.a" -o "$out/driver"
for r in 1 2;do python "$here/timed_run.py" "$out/driver" "$out/run$r" 2>"$out/run$r.time.txt";done
for f in summary fields ledger;do cmp "$out/run1/$f.csv" "$out/run2/$f.csv";done
