#!/usr/bin/env bash
set -euo pipefail
src=$(realpath "${1:?combined source}"); out=$(realpath -m "${2:?output}"); opt=${3:-O2}
test ! -e "$out";mkdir -p "$out/bin"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONHASHSEED=41
flags=(-std=c++20 "-$opt" -pthread -I"$src/include" -I"$src/tests" -I"$src/src/linalg")
lin=(passive_graph_kron passive_graph_box passive_graph_identification passive_graph_interval_identification passive_graph_nonlinear passive_graph_nonlinear_box csr_schur_certificate csr_block_response csr_goal_certificate reliable_cg_refinement csr_matrix csr_parallel_matvec conjugate_gradient incomplete_cholesky ic0_apply_dispatch symmetric_eigen)
optics=(optics optical_log_stack optical_stack_batch)
for f in "${lin[@]}";do "${CXX:-c++}" "${flags[@]}" -c "$src/src/linalg/$f.cpp" -o "$out/bin/$f.o";done
for f in "${optics[@]}";do "${CXX:-c++}" "${flags[@]}" -c "$src/src/physics/$f.cpp" -o "$out/bin/$f.o";done
ar rcs "$out/bin/core.a" "$out/bin/"*.o
bash "$(dirname "$(realpath "$0")")/generation6_wave2_full_core.sh" "$src" "$out/bin/core.a" "$out/qualification" 1 "$opt"
