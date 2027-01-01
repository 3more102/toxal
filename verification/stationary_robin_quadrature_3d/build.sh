#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname "$0")/../.." && pwd);cd "$root"
out=$1;opt=${2:-O2}
[[ "$opt" == O1 || "$opt" == O2 ]] || exit 2
[[ ! -e "$out" ]] || { echo "new output path required" >&2;exit 2; }
mkdir -p "$out";out=$(cd "$out" && pwd)
flags=(-std=c++20 "-$opt" -Wall -Wextra -Wpedantic -Wconversion -Wshadow -pthread -ffunction-sections -fdata-sections -Iinclude -Isrc/fem -Isrc/linalg -Itests)
sources=(
 src/fem/diffusion_3d.cpp src/fem/energy_balance_3d.cpp src/fem/conservative_face_heat_3d.cpp
 src/fem/affine_robin_operator_3d.cpp src/fem/constrained_diffusion.cpp src/fem/diffusion_nullspace.cpp
 src/fem/conductivity_3d.cpp src/fem/p1_flux_3d.cpp src/fem/mesh3d.cpp src/fem/tetrahedron_h1.cpp
 src/linalg/csr_matrix.cpp src/linalg/csr_parallel_matvec.cpp src/linalg/conjugate_gradient.cpp
 src/linalg/incomplete_cholesky.cpp src/linalg/ic0_apply_dispatch.cpp
)
objs=()
# One compiler at a time: reproducible scoped actual native solver build.
for f in "${sources[@]}"; do
 obj="$out/$(basename "$f" .cpp).o"; "${CXX:-c++}" "${flags[@]}" -c "$f" -o "$obj";objs+=("$obj")
done
"${CXX:-c++}" "${flags[@]}" -Wl,--gc-sections tests/test_main.cpp tests/test_stationary_robin_quadrature_3d.cpp "${objs[@]}" -o "$out/tests"
"$out/tests"|tee "$out/tests.log"
"${CXX:-c++}" "${flags[@]}" -Wl,--gc-sections tests/test_main.cpp tests/test_diffusion_3d.cpp tests/test_diffusion_matrix_free_3d.cpp tests/test_energy_balance_3d.cpp tests/test_conservative_face_heat_3d.cpp "${objs[@]}" -o "$out/legacy-tests"
"$out/legacy-tests"|tee "$out/legacy-tests.log"
"${CXX:-c++}" "${flags[@]}" -Wl,--gc-sections verification/stationary_robin_quadrature_3d/driver.cpp "${objs[@]}" -o "$out/driver"
"$out/driver" "$out/nodes.csv" "$out/cells.csv" "$out/faces.csv" > "$out/summary.csv"
python3 verification/stationary_robin_quadrature_3d/verify.py "$out"
