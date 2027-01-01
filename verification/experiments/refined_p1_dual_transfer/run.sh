#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/../../.." && pwd)
out=$(realpath -m "$1");opt=${2:-O2}
mkdir -p "$out";cd "$root"
flags=(-std=c++20 "-$opt" -Wall -Wextra -Wpedantic -Wconversion -Wshadow -Iinclude -Itests)
sources=(mesh_refinement_2d mesh_refinement_3d mesh2d mesh3d refined_p1_dual_transfer)
objects=()
for s in "${sources[@]}";do
 g++ "${flags[@]}" -c "src/fem/$s.cpp" -o "$out/$s.o"
 objects+=("$out/$s.o")
done
g++ "${flags[@]}" tests/test_main.cpp tests/test_mesh_refinement_2d.cpp tests/test_mesh_refinement_3d.cpp tests/test_refined_p1_dual_transfer.cpp "${objects[@]}" -o "$out/tests"
"$out/tests" | tee "$out/tests.log"
for app in driver controls;do
 g++ "${flags[@]}" "verification/experiments/refined_p1_dual_transfer/$app.cpp" "${objects[@]}" -o "$out/$app"
done
"$out/driver" > "$out/native.csv"
"$out/controls" > "$out/controls.csv"
python3 verification/experiments/refined_p1_dual_transfer/oracle.py "$out"
