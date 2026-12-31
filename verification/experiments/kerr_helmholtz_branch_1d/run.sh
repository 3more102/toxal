#!/bin/bash
set -euo pipefail
here="$(cd "$(dirname "$0")";pwd)";src="$(realpath "$1")";out="$(realpath -m "$2")";mode="${3:-O2}";mkdir -p "$out"
for f in src/physics/{optics,optical_helmholtz_1d,optical_kerr_helmholtz_1d}.cpp;do
 g++ -std=c++20 -"$mode" -I"$src/include" -c "$src/$f" -o "$out/$(basename "$f" .cpp).o"
done
ar rcs "$out/lib.a" "$out"/*.o
for test in test_optical_kerr_helmholtz_branch_1d test_optical_kerr_helmholtz_1d test_optical_helmholtz_1d;do
 extra=();if [[ "$test" == "test_optical_kerr_helmholtz_1d" ]];then extra=("$src/tests/test_main.cpp");fi
 g++ -std=c++20 -"$mode" -I"$src/include" -I"$src/tests" "$src/tests/$test.cpp" "${extra[@]}" "$out/lib.a" -o "$out/$test"
 "$out/$test"
done
g++ -std=c++20 -"$mode" -I"$src/include" "$here/driver.cpp" "$out/lib.a" -o "$out/driver"
for i in 1 2;do python "$here/timed_run.py" "$out/driver" "$out/run$i" 2>"$out/run$i.time.txt";done
for f in summary.csv points.csv fields.csv cells.csv attempts.csv;do cmp "$out/run1/$f" "$out/run2/$f";done
