#!/bin/bash
set -euo pipefail
here="$(cd "$(dirname "$0")";pwd)";src="$(realpath "$1")";out="$(realpath -m "$2")";opt="$3";mkdir -p "$out"
for path in linalg/csr_matrix linalg/symmetric_eigen physics/lorentz_dielectric_fit physics/passive_dispersion_fit physics/optical_fdtd_1d physics/optical_lorentz_fdtd_1d; do
  name="${path##*/}"
  g++ -std=c++20 -"$opt" -pthread -I"$src/include" -c "$src/src/$path.cpp" -o "$out/$name.o"
done
ar rcs "$out/native.a" "$out/"*.o
g++ -std=c++20 -"$opt" -pthread -I"$src/include" -I"$src/tests" "$src/tests/test_main.cpp" "$src/tests/test_passive_dispersion_fit.cpp" "$src/tests/test_lorentz_dielectric_fit.cpp" "$out/native.a" -o "$out/native_tests"
"$out/native_tests"
for t in test_optical_lorentz_fdtd_1d test_optical_fdtd_1d; do
 g++ -std=c++20 -"$opt" -pthread -I"$src/include" "$src/tests/$t.cpp" "$out/native.a" -o "$out/$t"
 "$out/$t"
done
g++ -std=c++20 -"$opt" -pthread -I"$src/include" "$here/driver.cpp" "$out/native.a" -o "$out/driver"
for r in 1 2; do python "$here/timed_run.py" "$out/driver" "$out/run$r" 2>"$out/run$r.time.txt"; done
for f in summary params samples trace trace_params singular derivatives; do cmp "$out/run1/$f.csv" "$out/run2/$f.csv"; done
