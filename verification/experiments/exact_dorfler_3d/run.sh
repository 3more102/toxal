#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/../../.." && pwd)
out=$(realpath -m "$1");opt=${2:-O2}
mkdir -p "$out";cd "$root"
flags=(-std=c++20 "-$opt" -Wall -Wextra -Wpedantic -Wconversion -Wshadow -Iinclude -Itests)
for s in mesh_refinement_3d mesh3d;do
 g++ "${flags[@]}" -c "src/fem/$s.cpp" -o "$out/$s.o"
done
g++ "${flags[@]}" tests/test_main.cpp tests/test_mesh_refinement_3d.cpp tests/test_exact_dorfler_3d.cpp "$out"/{mesh_refinement_3d,mesh3d}.o -o "$out/tests"
"$out/tests" | tee "$out/tests.log"
for app in driver controls;do
 g++ "${flags[@]}" "verification/experiments/exact_dorfler_3d/$app.cpp" "$out"/{mesh_refinement_3d,mesh3d}.o -o "$out/$app"
done
"$out/driver" > "$out/native.csv"
"$out/controls" > "$out/controls.csv"
python3 verification/experiments/exact_dorfler_3d/oracle.py "$out"
