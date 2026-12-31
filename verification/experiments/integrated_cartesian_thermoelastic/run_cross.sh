#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "$0")";pwd)"
src="$(realpath "$1")"
lib="$(realpath "$2")"
out="$(realpath -m "$3")"
mkdir -p "$out"
g++ -std=c++20 -O2 -I"$src/include" "$here/cross.cpp" "$lib" -pthread -o "$out/cross"
for i in 1 2; do python "$here/timed_run.py" "$out/cross" "$out/run$i" 2>"$out/time$i.txt"; done
for f in cross.csv cross-nodes.csv cross-cells.csv;do cmp "$out/run1/$f" "$out/run2/$f";done
OPENBLAS_NUM_THREADS=1 python "$here/cross_oracle.py" "$out/run1" >"$out/oracle.csv" 2>"$out/oracle.log"
