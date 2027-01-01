#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/../../.." && pwd)
out=$(realpath -m "$1"); opt=${2:-O2}
mkdir -p "$out"
cd "$root"
flags=(-std=c++20 "-$opt" -Wall -Wextra -Wpedantic -Wconversion -Wshadow -Iinclude -Itests)
for s in p1_flux_3d conductivity_3d tetrahedron_h1 mesh3d;do
 g++ "${flags[@]}" -c "src/fem/$s.cpp" -o "$out/$s.o"
done
g++ "${flags[@]}" tests/test_main.cpp tests/test_p1_flux_3d.cpp tests/test_p1_exact_flux_3d.cpp "$out"/{p1_flux_3d,conductivity_3d,tetrahedron_h1,mesh3d}.o -o "$out/tests"
"$out/tests" | tee "$out/tests.log"
g++ "${flags[@]}" verification/experiments/p1_exact_flux_3d/driver.cpp "$out"/{p1_flux_3d,conductivity_3d,tetrahedron_h1,mesh3d}.o -o "$out/driver"
"$out/driver" > "$out/native.csv"
python3 verification/experiments/p1_exact_flux_3d/oracle.py "$out"
g++ "${flags[@]}" verification/experiments/p1_exact_flux_3d/baseline.cpp "$out"/{p1_flux_3d,conductivity_3d,tetrahedron_h1,mesh3d}.o -o "$out/controls"
"$out/controls" > "$out/controls.csv"
