#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/../../.." && pwd)
out=$(realpath "$1"); baseline=$(realpath "$2")
cd "$root"
g++ -std=c++20 -O2 -Isrc/fem -Iinclude \
 -Devaluate_p1_tetrahedral_flux_3d=evaluate_p1_tetrahedral_flux_3d_baseline \
 -c "$baseline" -o "$out/baseline.o"
g++ -std=c++20 -O2 -Iinclude verification/experiments/p1_exact_flux_3d/benchmark.cpp \
 "$out"/{baseline,p1_flux_3d,conductivity_3d,tetrahedron_h1,mesh3d}.o -o "$out/benchmark"
"$out/benchmark"
