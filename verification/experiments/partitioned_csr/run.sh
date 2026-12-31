#!/bin/bash
set -euo pipefail
here="$(cd "$(dirname "$0")";pwd)";src="$(realpath "$1")";out="$(realpath -m "$2")";mode="${3:-O2}";mkdir -p "$out"
for f in src/linalg/{csr_matrix,csr_parallel_matvec,symmetric_eigen,partitioned_csr}.cpp;do
 g++ -std=c++20 -"$mode" -I"$src/include" -c "$src/$f" -o "$out/$(basename "$f" .cpp).o"
done
ar rcs "$out/lib.a" "$out"/*.o
g++ -std=c++20 -"$mode" -I"$src/include" -I"$src/tests" "$src/tests/test_main.cpp" "$src/tests/test_partitioned_csr.cpp" "$src/tests/test_csr_matrix.cpp" "$src/tests/test_csr_parallel_matvec.cpp" "$out/lib.a" -pthread -o "$out/tests"
"$out/tests"
g++ -std=c++20 -"$mode" -I"$src/include" "$here/driver.cpp" "$out/lib.a" -pthread -o "$out/driver"
for i in 1 2;do python "$here/timed_run.py" "$out/driver" "$out/run$i" 2>"$out/run$i.time.txt";done
for f in summary.csv samples.csv permutation.csv cg.csv cg_fields.csv;do cmp "$out/run1/$f" "$out/run2/$f";done
g++ -std=c++20 -"$mode" -I"$src/include" "$here/scaling.cpp" "$out/lib.a" -pthread -o "$out/scaling"
mkdir -p "$out/scale"
for layout in 0 1;do for parts in 1 4 16;do
 workers=$((parts>8?8:parts));python "$here/timed_run.py" "$out/scaling" 256 "$parts" "$workers" "$layout" >"$out/scale/s$layout-p$parts.csv" 2>"$out/scale/s$layout-p$parts.time.txt"
done;done
