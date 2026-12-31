#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "$0")";pwd)"
src="$(realpath "$1")";out="$(realpath -m "$2")";opt="${3:-O2}";mkdir -p "$out"
files=(src/linalg/csr_matrix.cpp src/linalg/csr_parallel_matvec.cpp src/linalg/conjugate_gradient.cpp src/linalg/incomplete_cholesky.cpp src/linalg/ic0_apply_dispatch.cpp src/fem/mesh3d.cpp src/fem/tetrahedron_h1.cpp src/fem/h1_space_3d.cpp src/fem/conductivity_3d.cpp src/fem/constrained_diffusion.cpp src/fem/diffusion_nullspace.cpp src/fem/diffusion_3d.cpp src/fem/p1_flux_3d.cpp src/fem/energy_balance_3d.cpp src/fem/transient_heat_3d.cpp src/physics/planar_absorption_heat_3d.cpp src/physics/planar_photothermal_3d.cpp src/physics/optical_helmholtz_1d.cpp src/physics/optics.cpp src/physics/cartesian_optical_heat_3d.cpp src/fvm/conservative_cell_transfer_3d.cpp src/fvm/steady_heat_3d.cpp src/physics/cartesian_tetra_heat_3d.cpp src/physics/electrothermal_3d.cpp src/physics/optical_electrothermal_3d.cpp)
pids=()
for f in "${files[@]}";do
 name="$(basename "$(dirname "$f")")_$(basename "$f" .cpp)"
 g++ -std=c++20 -"$opt" -I"$src/include" -c "$src/$f" -o "$out/$name.o" &
 pids+=("$!")
 if (( ${#pids[@]}>=2 ));then for pid in "${pids[@]}";do wait "$pid";done;pids=();fi
done
for pid in "${pids[@]}";do wait "$pid";done
ar rcs "$out/libnative.a" "$out"/*.o
g++ -std=c++20 -"$opt" -I"$src/include" -I"$src/tests" "$src/tests/test_main.cpp" "$src/tests/test_optical_electrothermal_3d.cpp" "$src/tests/test_cartesian_tetra_heat_3d.cpp" "$src/tests/test_cartesian_optical_heat_3d.cpp" "$src/tests/test_planar_photothermal_3d.cpp" "$src/tests/test_planar_absorption_heat_3d.cpp" "$src/tests/test_electrothermal_3d.cpp" "$out/libnative.a" -pthread -o "$out/tests"
"$out/tests"
g++ -std=c++20 -"$opt" -I"$src/include" "$here/driver.cpp" "$out/libnative.a" -pthread -o "$out/driver"
for i in 1 2;do python "$here/timed_run.py" "$out/driver" "$out/run$i" 2>"$out/run$i.time.txt";done
for f in summary.csv nodes.csv cells.csv source.csv optical.csv history.csv terminals.csv coupled_coupon.vtk;do cmp "$out/run1/$f" "$out/run2/$f";done
