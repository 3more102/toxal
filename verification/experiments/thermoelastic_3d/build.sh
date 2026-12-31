#!/usr/bin/env bash
set -euo pipefail
src=$(realpath "${1:?checkout}");out=$(realpath -m "${2:?output}");mode="${3:-O2}";mkdir -p "$out"
test "$(git -C "$src" rev-parse HEAD)" = 4fb27c9f09b0ed665d3190a391f41fe014cf5edc
test "$(git -C "$src" rev-parse HEAD^{tree})" = 6bb46251c75b9f27cdb414ecf8e1dcaae7b7e28f
files=(src/linalg/csr_matrix.cpp src/linalg/conjugate_gradient.cpp src/linalg/incomplete_cholesky.cpp src/linalg/ic0_apply_dispatch.cpp src/fem/mesh3d.cpp src/fem/tetrahedron_h1.cpp src/fem/h1_space_3d.cpp src/fem/conductivity_3d.cpp src/fem/constrained_diffusion.cpp src/fem/diffusion_nullspace.cpp src/fem/diffusion_3d.cpp src/fem/energy_balance_3d.cpp src/fem/p1_flux_3d.cpp src/physics/linear_elasticity_3d.cpp)
extra=()
if [ -f "$src/src/physics/thermoelastic_3d.cpp" ];then files+=(src/physics/thermoelastic_3d.cpp);extra+=("$src/tests/test_thermoelastic_3d.cpp");fi
pids=()
for f in "${files[@]}";do g++ -std=c++20 "-$mode" -Wall -Wextra -I"$src/include" -c "$src/$f" -o "$out/$(basename "$f" .cpp).o" & pids+=("$!");if (( ${#pids[@]}>=3 ));then for p in "${pids[@]}";do wait "$p";done;pids=();fi;done
for p in "${pids[@]}";do wait "$p";done
ar rcs "$out/libnative.a" "$out"/*.o
here=$(dirname "$(realpath "$0")")
g++ -std=c++20 "-$mode" -I"$src/include" -I"$src/tests" "$src/tests/test_main.cpp" "$src/tests/test_diffusion_3d.cpp" "$src/tests/test_energy_balance_3d.cpp" "$src/tests/test_linear_elasticity_3d.cpp" "${extra[@]}" "$out/libnative.a" -o "$out/native-tests"
if [ ${#extra[@]} -gt 0 ];then g++ -std=c++20 "-$mode" -I"$src/include" "$here/benchmark.cpp" "$out/libnative.a" -o "$out/benchmark";fi
