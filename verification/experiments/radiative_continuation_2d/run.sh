#!/bin/bash
set -euo pipefail
here="$(cd "$(dirname "$0")";pwd)";src="$(realpath "$1")";out="$(realpath -m "$2")";opt="${3:-O2}";mkdir -p "$out"
files=(src/linalg/csr_matrix.cpp src/linalg/csr_parallel_matvec.cpp src/linalg/conjugate_gradient.cpp src/linalg/incomplete_cholesky.cpp src/linalg/ic0_apply_dispatch.cpp src/fvm/steady_heat_2d.cpp src/fvm/radiative_continuation_2d.cpp)
for f in "${files[@]}";do name="$(basename "$(dirname "$f")")_$(basename "$f" .cpp)";g++ -std=c++20 -"$opt" -I"$src/include" -c "$src/$f" -o "$out/$name.o";done
ar rcs "$out/libnative.a" "$out"/*.o
g++ -std=c++20 -"$opt" -I"$src/include" -I"$src/tests" "$src/tests/test_main.cpp" "$src/tests/test_fvm_steady_heat_2d.cpp" "$src/tests/test_fvm_transient_heat_2d.cpp" "$src/tests/test_radiative_steady_heat_2d.cpp" "$src/tests/test_radiative_continuation_2d.cpp" "$out/libnative.a" -pthread -o "$out/tests"
"$out/tests"
g++ -std=c++20 -"$opt" -I"$src/include" "$here/driver.cpp" "$out/libnative.a" -pthread -o "$out/driver"
"$out/driver" "$out/raw"
OPENBLAS_NUM_THREADS=1 python "$here/oracle.py" "$out/raw" "$out/oracle"
