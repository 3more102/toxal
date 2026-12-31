#!/bin/bash
set -euo pipefail
here="$(cd "$(dirname "$0")";pwd)";src="$(realpath "$1")";out="$(realpath -m "$2")";opt="$3";mkdir -p "$out"
for name in optical_inverse_design optics optical_helmholtz_1d;do
 g++ -std=c++20 -"$opt" -Wall -Wextra -Wconversion -Wpedantic -fstack-usage -I"$src/include" -c "$src/src/physics/$name.cpp" -o "$out/$name.o"
done
for t in test_optical_inverse_design test_optical_helmholtz_1d test_helmholtz_power_audit test_optical_oblique_helmholtz_1d;do
 g++ -std=c++20 -"$opt" -I"$src/include" "$src/tests/$t.cpp" "$out/optical_inverse_design.o" "$out/optics.o" "$out/optical_helmholtz_1d.o" -o "$out/$t"
 "$out/$t"
done
g++ -std=c++20 -"$opt" -I"$src/include" "$here/driver.cpp" "$out/optical_inverse_design.o" "$out/optics.o" -o "$out/driver"
for r in 1 2;do python "$here/timed_run.py" "$out/driver" "$out/run$r" 2>"$out/run$r.time.txt";done
for f in summary.csv design.csv history.csv spectrum.csv;do cmp "$out/run1/$f" "$out/run2/$f";done
