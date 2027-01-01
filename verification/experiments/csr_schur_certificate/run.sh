#!/usr/bin/env bash
set -euo pipefail
src=$(realpath "$1");out=$(realpath -m "$2");mkdir -p "$out"
for o in O1 O2;do
 mkdir -p "$out/$o"
 flags=(-std=c++20 "-$o" -pthread -I"$src/include" -I"$src/tests" -I"$src/src/linalg")
 files=(csr_schur_certificate csr_block_response csr_goal_certificate reliable_cg_refinement csr_matrix csr_parallel_matvec conjugate_gradient incomplete_cholesky ic0_apply_dispatch symmetric_eigen)
 for f in "${files[@]}";do "${CXX:-c++}" "${flags[@]}" -c "$src/src/linalg/$f.cpp" -o "$out/$o/$f.o";done
 ar rcs "$out/$o/core.a" "$out/$o/"*.o
 tests=(csr_schur_certificate csr_block_response csr_goal_certificate reliable_cg_refinement conjugate_gradient csr_matrix)
 tf=();for t in "${tests[@]}";do tf+=("$src/tests/test_$t.cpp");done
 "${CXX:-c++}" "${flags[@]}" "$src/tests/test_main.cpp" "${tf[@]}" "$out/$o/core.a" -o "$out/$o/tests"
 "$out/$o/tests"
 "${CXX:-c++}" "${flags[@]}" "$src/verification/experiments/csr_schur_certificate/driver.cpp" "$out/$o/core.a" -o "$out/$o/driver"
 "$out/$o/driver" "$out/$o/raw"
 python "$src/verification/experiments/csr_schur_certificate/oracle.py" "$out/$o/raw"
done
for f in matrix.csv vectors.csv ports.csv summary.csv bounds.csv independent.csv;do cmp "$out/O1/raw/$f" "$out/O2/raw/$f";done
