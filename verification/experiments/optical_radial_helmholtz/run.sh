#!/bin/bash
set -euo pipefail
here="$(cd "$(dirname "$0")";pwd)";src="$(realpath "$1")";out="$(realpath -m "$2")";mode="${3:-O2}";mkdir -p "$out"
g++ -std=c++20 -"$mode" -I"$src/include" -c "$src/src/physics/optical_radial_helmholtz.cpp" -o "$out/radial.o"
g++ -std=c++20 -"$mode" -I"$src/include" "$src/tests/test_optical_radial_helmholtz.cpp" "$out/radial.o" -o "$out/tests"
"$out/tests"
# Preserve native 1D Helmholtz and oblique tests as independent regression.
g++ -std=c++20 -"$mode" -I"$src/include" -c "$src/src/physics/optical_helmholtz_1d.cpp" -o "$out/helm.o"
g++ -std=c++20 -"$mode" -I"$src/include" -c "$src/src/physics/optics.cpp" -o "$out/optics.o"
for test in test_optical_helmholtz_1d test_optical_oblique_helmholtz_1d;do
 g++ -std=c++20 -"$mode" -I"$src/include" "$src/tests/$test.cpp" "$out/helm.o" "$out/optics.o" -o "$out/$test"
 "$out/$test"
done
g++ -std=c++20 -"$mode" -I"$src/include" "$here/driver.cpp" "$out/radial.o" -o "$out/driver"
for i in 1 2;do
 python "$here/timed_run.py" "$out/driver" "$out/run$i" 2>"$out/run$i.time.txt"
done
for f in summary.csv fields.csv;do cmp "$out/run1/$f" "$out/run2/$f";done
g++ -std=c++20 -"$mode" -I"$src/include" "$here/scaling.cpp" "$out/radial.o" -o "$out/scaling"
for n in 10000 50000 100000;do python "$here/timed_run.py" "$out/scaling" "$n" >"$out/scaling-$n.csv" 2>"$out/scaling-$n.time.txt";done
