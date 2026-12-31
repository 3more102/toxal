#!/bin/bash
set -euo pipefail
here="$(cd "$(dirname "$0")";pwd)";src="$(realpath "$1")";out="$(realpath -m "$2")";mode="${3:-O2}";mkdir -p "$out"
files=(src/fem/mesh2d.cpp src/linalg/{csr_matrix,csr_parallel_matvec,conjugate_gradient,incomplete_cholesky,ic0_apply_dispatch,symmetric_eigen,sparse_symmetric_eigen}.cpp src/physics/{scalar_optical_cavity_2d,scalar_cavity_sensitivity_2d}.cpp)
pids=()
for f in "${files[@]}";do
 g++ -std=c++20 -pthread -"$mode" -I"$src/include" -c "$src/$f" -o "$out/$(basename "$f" .cpp).o" &
 pids+=("$!");if (( ${#pids[@]}>=2 ));then for pid in "${pids[@]}";do wait "$pid";done;pids=();fi
done
for pid in "${pids[@]}";do wait "$pid";done
ar rcs "$out/libnative.a" "$out"/*.o
for test in test_scalar_cavity_sensitivity_2d test_scalar_optical_cavity_2d;do
 g++ -std=c++20 -pthread -"$mode" -I"$src/include" "$src/tests/$test.cpp" "$out/libnative.a" -o "$out/$test"
 "$out/$test"
done
g++ -std=c++20 -pthread -"$mode" -I"$src/include" -I"$src/tests" "$src/tests/test_main.cpp" "$src/tests/test_sparse_symmetric_eigen.cpp" "$out/libnative.a" -o "$out/original"
"$out/original"
g++ -std=c++20 -pthread -"$mode" -I"$src/include" "$here/driver.cpp" "$out/libnative.a" -o "$out/driver"
for i in 1 2;do python "$here/timed_run.py" "$out/driver" "$out/run$i" 2>"$out/run$i.time.txt";done
for f in summary.csv nodes.csv cells.csv eigenvalues.csv projectors.csv fields.csv;do cmp "$out/run1/$f" "$out/run2/$f";done
