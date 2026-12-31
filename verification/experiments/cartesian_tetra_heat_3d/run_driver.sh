#!/bin/bash
set -euo pipefail
here="$(cd "$(dirname "$0")";pwd)";src="$(realpath "$1")";out="$(realpath -m "$2")";opt="$3"
g++ -std=c++20 -"$opt" -I"$src/include" "$here/driver.cpp" "$out/libnative.a" -o "$out/driver"
for r in 1 2;do python "$here/timed_run.py" "$out/driver" "$out/run$r" 2>"$out/run$r.time.txt";done
for f in summary.csv nodes.csv cells.csv source.csv optical.csv cartesian_tetra_coupon.vtk;do cmp "$out/run1/$f" "$out/run2/$f";done
