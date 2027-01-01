#!/bin/bash
set -euo pipefail
src=$(realpath "$1");out=$(realpath -m "$2");opt=${3:-O2}
test ! -e "$out";mkdir -p "$out"
flags=(-std=c++20 "-$opt" -pthread -I"$src/include" -I"$src/tests" -I"$src/src/linalg")
files=(csr_matrix csr_parallel_matvec conjugate_gradient incomplete_cholesky ic0_apply_dispatch symmetric_eigen reliable_cg_refinement compatible_graph_laplacian passive_graph_uniformization driven_graph_uniformization csr_goal_certificate scheduled_driven_graph passive_graph_kron csr_goal_adaptive passive_graph_sensitivity passive_graph_box passive_graph_box_partition csr_block_response)
# All experiments and relevant regressions link one common native static library.
for f in "${files[@]}";do "${CXX:-g++}" "${flags[@]}" -c "$src/src/linalg/$f.cpp" -o "$out/$f.o";done
ar rcs "$out/native.a" "$out/"*.o
tests=(csr_matrix conjugate_gradient reliable_cg_refinement compatible_graph_laplacian passive_graph_uniformization driven_graph_uniformization csr_goal_certificate scheduled_driven_graph passive_graph_kron csr_goal_adaptive passive_graph_sensitivity passive_graph_box passive_graph_box_partition csr_block_response)
paths=();for t in "${tests[@]}";do paths+=("$src/tests/test_$t.cpp");done
"${CXX:-g++}" "${flags[@]}" "$src/tests/test_main.cpp" "${paths[@]}" "$out/native.a" -o "$out/regression"
"$out/regression"
"${CXX:-g++}" "${flags[@]}" "$src/tests/test_main.cpp" "$src/tests/test_generation6_wave1_interactions.cpp" "$out/native.a" -o "$out/cross_regression"
"$out/cross_regression"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for d in csr_goal_certificate scheduled_driven_graph passive_graph_kron csr_goal_adaptive passive_graph_sensitivity passive_graph_box passive_graph_box_partition csr_block_response;do
 expdir="$src/verification/experiments/$d";raw="$out/$d.raw";mkdir -p "$raw"
 "${CXX:-g++}" "${flags[@]}" "$expdir/driver.cpp" "$out/native.a" -o "$out/$d"
 case "$d" in
 csr_goal_certificate|csr_goal_adaptive|csr_block_response) "$out/$d" "$raw";python "$expdir/oracle.py" "$raw";;
 scheduled_driven_graph) "$out/$d" "$raw/ledger.csv" >"$raw/results.csv";python "$expdir/oracle.py" "$raw/results.csv" "$raw/ledger.csv";;
 *) "$out/$d" >"$raw/results.csv";python "$expdir/oracle.py" "$raw/results.csv";;
 esac
 if [[ "$d" == passive_graph_kron ]];then python "$src/verification/ci/generation6_wave1_kron_exact.py" "$raw/results.csv";fi
done
