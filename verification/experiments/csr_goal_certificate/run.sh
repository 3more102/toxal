#!/usr/bin/env bash
set -euo pipefail
src=$(realpath "$1");out=$(realpath -m "$2"); mkdir -p "$out"
for o in O1 O2;do
 mkdir -p "$out/$o"
 flags=(-std=c++20 "-$o" -pthread -I"$src/include" -I"$src/tests" -I"$src/src/linalg")
 sources=("$src/src/linalg/csr_goal_certificate.cpp" "$src/src/linalg/csr_matrix.cpp" "$src/src/linalg/csr_parallel_matvec.cpp")
 "${CXX:-c++}" "${flags[@]}" "$src/tests/test_main.cpp" "$src/tests/test_csr_goal_certificate.cpp" "${sources[@]}" -o "$out/$o/tests"
 "$out/$o/tests"
 "${CXX:-c++}" "${flags[@]}" "$src/verification/experiments/csr_goal_certificate/driver.cpp" "${sources[@]}" -o "$out/$o/driver"
 "$out/$o/driver" "$out/$o/raw"
 python "$src/verification/experiments/csr_goal_certificate/oracle.py" "$out/$o/raw"
done
for f in matrix.csv vectors.csv summary.csv independent.csv;do cmp "$out/O1/raw/$f" "$out/O2/raw/$f";done
