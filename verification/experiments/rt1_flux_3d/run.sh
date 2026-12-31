#!/bin/bash
set -euo pipefail
here="$(cd "$(dirname "$0")";pwd)";src="$(realpath "$1")";out="$(realpath -m "$2")";opt="$3";mkdir -p "$out"
for f in rt1_flux_3d mesh3d;do g++ -std=c++20 -"$opt" -I"$src/include" -c "$src/src/fem/$f.cpp" -o "$out/$f.o";done
g++ -std=c++20 -"$opt" -I"$src/include" -I"$src/tests" "$src/tests/test_main.cpp" "$src/tests/test_rt1_flux_3d.cpp" "$out/"*.o -o "$out/native-tests"
"$out/native-tests"
g++ -std=c++20 -"$opt" -I"$src/include" "$here/driver.cpp" "$out/"*.o -o "$out/driver"
for r in 1 2;do
 python "$here/timed_run.py" "$out/driver" "$out/run$r" 2>"$out/run$r.time.txt"
 (cd "$out/run$r";sha256sum summary.csv nodes.csv cells.csv faces.csv samples.csv >science.sha256)
 # Keep representative raw data, remove duplicate data only after recording hashes.
 if [ "$r" = 2 ];then cmp "$out/run1/science.sha256" "$out/run2/science.sha256"; rm "$out/run2/"{summary,nodes,cells,faces,samples}.csv;fi
done
