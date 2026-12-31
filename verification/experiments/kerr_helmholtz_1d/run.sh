#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "$0")";pwd)"
src="$(realpath "$1")"; out="$(realpath -m "$2")"; opt="${3:-O2}"
mkdir -p "$out"
for f in src/physics/optics.cpp src/physics/optical_helmholtz_1d.cpp src/physics/optical_kerr_helmholtz_1d.cpp;do
 g++ -std=c++20 -"$opt" -I"$src/include" -c "$src/$f" -o "$out/$(basename "$f" .cpp).o"
done
ar rcs "$out/libnative.a" "$out"/*.o
g++ -std=c++20 -"$opt" -I"$src/include" -I"$src/tests" "$src/tests/test_main.cpp" "$src/tests/test_optical_kerr_helmholtz_1d.cpp" "$out/libnative.a" -o "$out/tests"
"$out/tests"
g++ -std=c++20 -"$opt" -I"$src/include" "$src/tests/test_optical_helmholtz_1d.cpp" "$out/libnative.a" -o "$out/original"
"$out/original"
g++ -std=c++20 -"$opt" -I"$src/include" "$here/driver.cpp" "$out/libnative.a" -o "$out/driver"
for i in 1 2;do python "$here/timed_run.py" "$out/driver" "$out/run$i" 2>"$out/run$i.time.txt";done
for f in summary fields cells stages;do cmp "$out/run1/$f.csv" "$out/run2/$f.csv";done
