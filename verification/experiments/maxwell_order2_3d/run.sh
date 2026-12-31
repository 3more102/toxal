#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "$0")";pwd)"
src="$(realpath "$1")"; out="$(realpath -m "$2")"; opt="${3:-O2}"
mkdir -p "$out"
files=(src/fem/mesh3d.cpp src/fem/tetrahedron_h1.cpp src/fem/nedelec_tetrahedron_3d.cpp src/fem/nedelec_order2_3d.cpp src/physics/maxwell_3d.cpp src/physics/maxwell_cavity_3d.cpp src/physics/maxwell_cavity_order2_3d.cpp src/linalg/csr_matrix.cpp src/linalg/csr_parallel_matvec.cpp src/linalg/symmetric_eigen.cpp)
for f in "${files[@]}";do
 g++ -std=c++20 -"$opt" -ffunction-sections -fdata-sections -I"$src/include" -c "$src/$f" -o "$out/$(basename "$f" .cpp).o"
done
ar rcs "$out/libnative.a" "$out"/*.o
g++ -std=c++20 -"$opt" -Wl,--gc-sections -I"$src/include" -I"$src/tests" "$src/tests/test_main.cpp" "$src/tests/test_maxwell_cavity_order2_3d.cpp" "$src/tests/test_maxwell_cavity_3d.cpp" "$src/tests/test_nedelec_scale_covariance.cpp" "$out/libnative.a" -pthread -o "$out/tests"
"$out/tests"
g++ -std=c++20 -"$opt" -Wl,--gc-sections -I"$src/include" "$here/driver.cpp" "$out/libnative.a" -pthread -o "$out/driver"
for i in 1 2;do python "$here/timed_run.py" "$out/driver" "$out/run$i" 2>"$out/run$i.time.txt";done
for f in local evaluation geometry summary dofs matrices eigen nodes cells;do cmp "$out/run1/$f.csv" "$out/run2/$f.csv";done
