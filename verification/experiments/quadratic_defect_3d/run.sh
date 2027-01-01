#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/../../.." && pwd)
out=$(realpath -m "$1")
opt=${2:-O2}
mkdir -p "$out"
cd "$root"
flags=(-std=c++20 "-$opt" -Wall -Wextra -Wpedantic -Wconversion -Wshadow -Iinclude -Itests)
for s in mesh3d tetrahedron_h1 quadratic_defect_3d error_norms_3d; do
    g++ "${flags[@]}" -c "src/fem/$s.cpp" -o "$out/$s.o"
done
g++ "${flags[@]}" tests/test_main.cpp tests/test_quadratic_defect_3d.cpp "$out"/*.o -o "$out/tests"
"$out/tests" | tee "$out/tests.log"
g++ "${flags[@]}" verification/experiments/quadratic_defect_3d/driver.cpp "$out"/*.o -o "$out/driver"
"$out/driver" > "$out/native.csv" 2> "$out/convergence.csv"
python3 verification/experiments/quadratic_defect_3d/oracle.py "$out"
