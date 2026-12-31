#!/bin/bash
set -euo pipefail
here="$(cd "$(dirname "$0")";pwd)";src="$(realpath "$1")";out="$(realpath -m "$2")";opt="$3";mkdir -p "$out"
for name in optical_fdtd_pml_3d optical_fdtd_3d optical_fdtd_1d;do
 g++ -std=c++20 -"$opt" -Wall -Wextra -Wconversion -Wpedantic -fstack-usage -I"$src/include" -c "$src/src/physics/$name.cpp" -o "$out/$name.o"
done
for t in test_optical_fdtd_pml_3d test_optical_fdtd_3d test_optical_fdtd_1d test_optical_fdtd_open_1d;do
 g++ -std=c++20 -"$opt" -I"$src/include" "$src/tests/$t.cpp" "$out/optical_fdtd_pml_3d.o" "$out/optical_fdtd_3d.o" "$out/optical_fdtd_1d.o" -o "$out/$t"
 "$out/$t"
done
g++ -std=c++20 -"$opt" -I"$src/include" "$here/driver.cpp" "$out/optical_fdtd_pml_3d.o" -o "$out/driver"
for r in 1 2;do python "$here/timed_run.py" "$out/driver" "$out/run$r" 2>"$out/run$r.time.txt";done
for f in summary.csv history.csv samples.csv dense.csv corner.csv corner_final.vtk;do cmp "$out/run1/$f" "$out/run2/$f";done
