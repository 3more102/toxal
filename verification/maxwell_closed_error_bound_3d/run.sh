#!/bin/bash
set -euo pipefail
here="$(cd "$(dirname "$0")";pwd)";src="$(realpath "$1")";out="$(realpath -m "$2")";mode="${3:-O2}";mkdir -p "$out"
files=(src/fem/{mesh3d,tetrahedron_h1,nedelec_tetrahedron_3d}.cpp src/linalg/{csr_matrix,csr_parallel_matvec,gmres,symmetric_eigen,conjugate_gradient,incomplete_cholesky,ic0_apply_dispatch}.cpp src/physics/{maxwell_3d,maxwell_cavity_3d,maxwell_closed_response_3d,maxwell_closed_error_bound_3d}.cpp)
pids=()
for f in "${files[@]}";do
 g++ -std=c++20 -pthread -"$mode" -I"$src/include" -c "$src/$f" -o "$out/$(basename "$f" .cpp).o" &
 pids+=("$!");if (( ${#pids[@]}>=2 ));then for pid in "${pids[@]}";do wait "$pid";done;pids=();fi
done
for pid in "${pids[@]}";do wait "$pid";done
ar rcs "$out/libnative.a" "$out"/*.o
g++ -std=c++20 -pthread -"$mode" -I"$src/include" "$src/tests/test_maxwell_closed_error_bound_3d.cpp" "$out/libnative.a" -o "$out/test"
"$out/test"
g++ -std=c++20 -pthread -"$mode" -I"$src/include" "$src/tests/test_maxwell_closed_response_3d.cpp" "$out/libnative.a" -o "$out/previous"
"$out/previous"
g++ -std=c++20 -pthread -"$mode" -I"$src/include" -I"$src/tests" "$src/tests/test_main.cpp" "$src/tests/test_maxwell_3d.cpp" "$src/tests/test_maxwell_power_audit_3d.cpp" "$out/libnative.a" -o "$out/original-tests"
"$out/original-tests"
g++ -std=c++20 -pthread -"$mode" -I"$src/include" "$here/driver.cpp" "$out/libnative.a" -o "$out/driver"
for i in 1 2;do
 python "$here/timed_run.py" "$out/driver" "$out/run$i" 2>"$out/run$i.time.txt"
done
for f in summary.csv fields.csv matrix.csv nodes.csv cells.csv edges.csv;do cmp "$out/run1/$f" "$out/run2/$f";done

g++ -std=c++20 -pthread -"$mode" -I"$src/include" "$here/small_loss.cpp" "$out/libnative.a" -o "$out/small_loss"
"$out/small_loss" >"$out/small_loss.csv"
python "$here/small_loss_oracle.py" "$out/small_loss.csv" >"$out/small_loss.log"
