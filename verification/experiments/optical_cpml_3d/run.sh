#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "$0")";pwd)"
src="$(realpath "$1")"; out="$(realpath -m "$2")"; opt="${3:-O2}"
mkdir -p "$out"
files=(src/physics/optical_fdtd_3d.cpp src/physics/optical_fdtd_pml_3d.cpp src/physics/optical_fdtd_cpml_3d.cpp)
for f in "${files[@]}";do g++ -std=c++20 -"$opt" -I"$src/include" -c "$src/$f" -o "$out/$(basename "$f" .cpp).o";done
ar rcs "$out/libnative.a" "$out"/*.o
g++ -std=c++20 -"$opt" -I"$src/include" -I"$src/tests" "$src/tests/test_main.cpp" "$src/tests/test_optical_fdtd_cpml_3d.cpp" "$out/libnative.a" -o "$out/tests"
"$out/tests"
for test in optical_fdtd_3d optical_fdtd_pml_3d;do
 g++ -std=c++20 -"$opt" -I"$src/include" "$src/tests/test_$test.cpp" "$out/libnative.a" -o "$out/$test"
 "$out/$test"
done
g++ -std=c++20 -"$opt" -I"$src/include" "$here/driver.cpp" "$out/libnative.a" -o "$out/driver"
python "$here/timed_run.py" "$out/driver" "$out/run1" 2>"$out/run1.time.txt"
python "$here/timed_run.py" "$out/driver" "$out/refine" refine 2>"$out/refine.time.txt"
g++ -std=c++20 -"$opt" -I"$src/include" "$here/vtk_driver.cpp" "$out/libnative.a" -o "$out/vtk_driver"
python "$here/timed_run.py" "$out/vtk_driver" "$out/late_state.vtk" 2>"$out/vtk.time.txt"
