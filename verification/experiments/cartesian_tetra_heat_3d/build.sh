#!/bin/bash
set -euo pipefail
src="$(realpath "$1")";out="$(realpath -m "$2")";opt="$3";mkdir -p "$out"
files=(src/linalg/csr_matrix.cpp src/linalg/conjugate_gradient.cpp src/linalg/incomplete_cholesky.cpp src/linalg/ic0_apply_dispatch.cpp src/fem/mesh3d.cpp src/fem/tetrahedron_h1.cpp src/fem/h1_space_3d.cpp src/fem/conductivity_3d.cpp src/fem/constrained_diffusion.cpp src/fem/diffusion_nullspace.cpp src/fem/diffusion_3d.cpp src/fem/p1_flux_3d.cpp src/fem/energy_balance_3d.cpp src/fem/transient_heat_3d.cpp src/physics/planar_absorption_heat_3d.cpp src/physics/planar_photothermal_3d.cpp src/physics/optical_helmholtz_1d.cpp src/physics/optics.cpp src/physics/cartesian_optical_heat_3d.cpp src/fvm/conservative_cell_transfer_3d.cpp src/fvm/steady_heat_3d.cpp src/physics/cartesian_tetra_heat_3d.cpp)
pids=()
for f in "${files[@]}";do
 # FVM and FEM transient/steady basenames differ except actual same named;
 # prefix path parent to avoid object collisions.
 name="$(basename "$(dirname "$f")")_$(basename "$f" .cpp)"
 g++ -std=c++20 -"$opt" -fstack-usage -I"$src/include" -c "$src/$f" -o "$out/$name.o" &
 pids+=("$!")
 if (( ${#pids[@]}>=2 ));then for pid in "${pids[@]}";do wait "$pid";done;pids=();fi
done
for pid in "${pids[@]}";do wait "$pid";done
ar rcs "$out/libnative.a" "$out"/*.o
g++ -std=c++20 -"$opt" -I"$src/include" -I"$src/tests" "$src/tests/test_main.cpp" "$src/tests/test_cartesian_tetra_heat_3d.cpp" "$out/libnative.a" -o "$out/focused"
"$out/focused"
g++ -std=c++20 -"$opt" -I"$src/include" -I"$src/tests" "$src/tests/test_main.cpp" "$src/tests/test_cartesian_optical_heat_3d.cpp" "$src/tests/test_planar_photothermal_3d.cpp" "$src/tests/test_planar_absorption_heat_3d.cpp" "$out/libnative.a" -o "$out/original"
"$out/original"
