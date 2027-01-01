#!/usr/bin/env bash
set -euo pipefail
src=$(realpath "${1:?combined source}");out=$(realpath -m "${2:?output}");opt=${3:-O2}
test ! -e "$out";mkdir -p "$out/bin"
flags=(-std=c++20 "-$opt" -pthread -I"$src/include" -I"$src/tests" -I"$src/src/linalg")
lin=(passive_graph_kron passive_graph_box passive_graph_nonlinear passive_graph_nonlinear_box passive_graph_nonlinear_tightening passive_graph_nonlinear_schedule conjugate_gradient csr_matrix csr_parallel_matvec ic0_apply_dispatch incomplete_cholesky)
fvm=(conservative_cell_transfer_3d capacity_weighted_cell_transfer_3d steady_heat_3d)
optics=(optics optical_log_stack optical_oblique_log_stack optical_log_sensitivity optical_layer_absorption_log optical_stack_batch)
for f in "${lin[@]}";do "${CXX:-c++}" "${flags[@]}" -c "$src/src/linalg/$f.cpp" -o "$out/bin/$f.o";done
for f in "${fvm[@]}";do "${CXX:-c++}" "${flags[@]}" -c "$src/src/fvm/$f.cpp" -o "$out/bin/$f.o";done
for f in "${optics[@]}";do "${CXX:-c++}" "${flags[@]}" -c "$src/src/physics/$f.cpp" -o "$out/bin/$f.o";done
ar rcs "$out/bin/core.a" "$out/bin/"*.o
bash "$(dirname "$(realpath "$0")")/generation6_wave3_full_core.sh" "$src" "$out/bin/core.a" "$out/qualification" 1 "$opt"
