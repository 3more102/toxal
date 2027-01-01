#!/usr/bin/env bash
set -euo pipefail
src=$(realpath "${1:?checkout}");out=$(realpath -m "${2:?output}");mode="${3:-O2}";mkdir -p "$out";here="$(dirname "$(realpath "$0")")"
files=(src/linalg/csr_matrix.cpp src/linalg/csr_parallel_matvec.cpp src/linalg/conjugate_gradient.cpp src/linalg/incomplete_cholesky.cpp src/linalg/ic0_apply_dispatch.cpp src/linalg/symmetric_eigen.cpp)
extra=()
if [ -f "$src/src/linalg/compatible_graph_laplacian.cpp" ];then files+=(src/linalg/compatible_graph_laplacian.cpp);extra+=("$src/tests/test_compatible_graph_laplacian.cpp");fi
pids=()
for f in "${files[@]}";do g++ -std=c++20 "-$mode" -pthread -I"$src/include" -c "$src/$f" -o "$out/$(basename "$f" .cpp).o" & pids+=("$!");if (( ${#pids[@]}>=3 ));then for p in "${pids[@]}";do wait "$p";done;pids=();fi;done
for p in "${pids[@]}";do wait "$p";done
ar rcs "$out/libnative.a" "$out"/*.o
g++ -std=c++20 "-$mode" -pthread -I"$src/include" -I"$src/tests" "$src/tests/test_main.cpp" "$src/tests/test_conjugate_gradient.cpp" "$src/tests/test_csr_matrix.cpp" "${extra[@]}" "$out/libnative.a" -o "$out/native-tests"
if [ "${#extra[@]}" -gt 0 ] && [ -f "$here/benchmark.cpp" ];then g++ -std=c++20 "-$mode" -pthread -I"$src/include" "$here/benchmark.cpp" "$out/libnative.a" -o "$out/benchmark";fi
