#!/bin/bash
set -euo pipefail
src=$(realpath "$1");out=$(realpath -m "$2");opt=${3:-O2}
test ! -e "$out";mkdir -p "$out"
files=(src/linalg/csr_matrix.cpp src/linalg/csr_parallel_matvec.cpp src/linalg/conjugate_gradient.cpp src/linalg/incomplete_cholesky.cpp src/linalg/ic0_apply_dispatch.cpp src/linalg/symmetric_eigen.cpp src/linalg/compatible_graph_laplacian.cpp src/linalg/passive_graph_uniformization.cpp src/linalg/driven_graph_uniformization.cpp src/fvm/steady_heat_3d.cpp)
# A single integrated static library used for every test and driver.
for f in "${files[@]}";do g++ -std=c++20 -"$opt" -pthread -I"$src/include" -c "$src/$f" -o "$out/$(basename "$f" .cpp).o";done
ar rcs "$out/native.a" "$out"/*.o
tests=(test_main test_conjugate_gradient test_csr_matrix test_compatible_graph_laplacian test_passive_graph_uniformization test_driven_graph_uniformization test_fvm_transient_heat_3d)
paths=();for t in "${tests[@]}";do paths+=("$src/tests/$t.cpp");done
g++ -std=c++20 -"$opt" -pthread -I"$src/include" -I"$src/tests" "${paths[@]}" "$out/native.a" -o "$out/regression"
"$out/regression"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for d in compatible_graph_laplacian passive_graph_uniformization event_aligned_heat driven_graph_uniformization;do
 expdir="$src/verification/experiments/$d";driver="$expdir/driver.cpp";test -f "$driver"||driver="$expdir/benchmark.cpp"
 g++ -std=c++20 -"$opt" -pthread -I"$src/include" "$driver" "$out/native.a" -o "$out/$d"
 mkdir -p "$out/$d.raw"
 case "$d" in
 compatible_graph_laplacian|event_aligned_heat) "$out/$d" "$out/$d.raw";python "$expdir/oracle.py" "$out/$d.raw";;
 *) "$out/$d" > "$out/$d.raw/results.csv";python "$expdir/oracle.py" "$out/$d.raw/results.csv";;
 esac
done
