#!/bin/bash
set -euo pipefail
src=$(realpath "$1");out=$(realpath -m "$2");opt=$3
mkdir -p "$out"
files=(src/linalg/csr_matrix.cpp src/linalg/csr_parallel_matvec.cpp src/linalg/conjugate_gradient.cpp src/linalg/incomplete_cholesky.cpp src/linalg/ic0_apply_dispatch.cpp src/fem/mesh3d.cpp src/fem/tetrahedron_h1.cpp src/fem/h1_space_3d.cpp src/fem/conductivity_3d.cpp src/fem/constrained_diffusion.cpp src/fem/diffusion_nullspace.cpp src/fem/diffusion_3d.cpp src/fem/p1_flux_3d.cpp src/fem/energy_balance_3d.cpp src/physics/thermal_reduced_basis_3d.cpp src/physics/thermal_discrete_certificate_3d.cpp)
for f in "${files[@]}";do g++ -std=c++20 -"$opt" -pthread -I"$src/include" -MMD -MF "$out/$(basename "$f" .cpp).d" -c "$src/$f" -o "$out/$(basename "$f" .cpp).o";done
ar rcs "$out/libnative.a" "$out"/*.o
g++ -std=c++20 -"$opt" -pthread -I"$src/include" -I"$src/tests" "$src/tests/test_main.cpp" "$src/tests/test_thermal_discrete_certificate_3d.cpp" "$src/tests/test_thermal_conductivity_box_3d.cpp" "$out/libnative.a" -o "$out/tests"
"$out/tests"
g++ -std=c++20 -"$opt" -pthread -I"$src/include" "$src/verification/experiments/thermal_conductivity_box_3d/driver.cpp" "$out/libnative.a" -o "$out/driver"
"$out/driver" >"$out/leaves.csv"
