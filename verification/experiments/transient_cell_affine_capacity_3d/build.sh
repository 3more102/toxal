#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/../../.." && pwd)
out=$(realpath -m "$1");opt=${2:-O2}
mkdir -p "$out";cd "$root"
flags=(-std=c++20 "-$opt" -Wall -Wextra -Wpedantic -Wconversion -Wshadow -Iinclude -Itests -pthread -ffunction-sections -fdata-sections)
sources=(fem/transient_heat_3d fem/adaptive_heat_3d fem/nonlinear_heat_step_3d fem/mesh3d fem/tetrahedron_h1 fem/conductivity_3d linalg/csr_matrix linalg/csr_parallel_matvec linalg/conjugate_gradient linalg/incomplete_cholesky linalg/ic0_apply_dispatch)
objects=()
for s in "${sources[@]}";do
 o="$out/${s##*/}.o"
 g++ "${flags[@]}" -c "src/$s.cpp" -o "$o"
 objects+=("$o")
done
g++ "${flags[@]}" -Wl,--gc-sections tests/test_main.cpp tests/test_transient_heat_3d.cpp tests/test_transient_cell_affine_capacity_3d.cpp "${objects[@]}" -o "$out/tests"
"$out/tests" | tee "$out/tests.log"
g++ "${flags[@]}" -Wl,--gc-sections verification/experiments/transient_cell_affine_capacity_3d/driver.cpp "${objects[@]}" -o "$out/driver"
"$out/driver" "$out"
python3 verification/experiments/transient_cell_affine_capacity_3d/oracle.py "$out"
