#!/usr/bin/env bash
set -euo pipefail
src=$(realpath "${1:?source public clone}");out=$(realpath -m "${2:?new output dir}");mode="${3:-O2}"
mkdir -p "$out"
test "$(git -C "$src" rev-parse HEAD)" = 4fb27c9f09b0ed665d3190a391f41fe014cf5edc
test "$(git -C "$src" rev-parse 'HEAD^{tree}')" = 6bb46251c75b9f27cdb414ecf8e1dcaae7b7e28f
test -z "$(git -C "$src" status --porcelain)"
files=(src/linalg/csr_matrix.cpp src/linalg/conjugate_gradient.cpp src/linalg/incomplete_cholesky.cpp src/linalg/ic0_apply_dispatch.cpp src/fem/mesh3d.cpp src/fem/tetrahedron_h1.cpp src/fem/h1_space_3d.cpp src/fem/conductivity_3d.cpp src/fem/constrained_diffusion.cpp src/fem/diffusion_nullspace.cpp src/fem/diffusion_3d.cpp src/fem/transient_heat_3d.cpp src/fem/nonlinear_heat_step_3d.cpp src/fem/adaptive_heat_3d.cpp src/io/vtk_legacy_3d.cpp)
pids=()
for f in "${files[@]}"; do
  g++ -std=c++20 "-$mode" -I"$src/include" -c "$src/$f" -o "$out/$(basename "$f" .cpp).o" &
  pids+=("$!")
  if (( ${#pids[@]} >= 2 )); then for p in "${pids[@]}"; do wait "$p"; done; pids=();fi
done
for p in "${pids[@]}";do wait "$p";done
ar rcs "$out/libnative.a" "$out"/*.o
g++ -std=c++20 "-$mode" -I"$src/include" "$(dirname "$(realpath "$0")")/case100.cpp" "$out/libnative.a" -o "$out/case100"
g++ -std=c++20 "-$mode" -I"$src/include" -I"$src/tests" "$src/tests/test_main.cpp" "$src/tests/test_transient_heat_3d.cpp" "$out/libnative.a" -o "$out/native_tests"
"$out/native_tests" > "$out/native-tests.log"
