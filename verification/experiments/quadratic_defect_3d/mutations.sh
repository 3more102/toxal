#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/../../.." && pwd)
base=$(realpath "$1")
out=$(realpath -m "$2")
mkdir -p "$out"
cd "$root"
for name in mass_factor edge_lift gradient_factor; do
    case "$name" in
      mass_factor) sed 's/local_l2\/840.0L/local_l2\/720.0L/' src/fem/quadratic_defect_3d.cpp ;;
      edge_lift) sed 's/+2.0L\*e\[i\]/+1.0L*e[i]/' src/fem/quadratic_defect_3d.cpp ;;
      gradient_factor) sed 's/4.0L\*e\[i\]/2.0L*e[i]/g' src/fem/quadratic_defect_3d.cpp ;;
    esac > "$out/$name.cpp"
    g++ -std=c++20 -O2 -Iinclude -Itests -c "$out/$name.cpp" -o "$out/$name.o"
    g++ -std=c++20 -O2 -Iinclude -Itests tests/test_main.cpp tests/test_quadratic_defect_3d.cpp \
      "$out/$name.o" "$base/mesh3d.o" "$base/tetrahedron_h1.o" "$base/error_norms_3d.o" -o "$out/$name"
    if "$out/$name" > "$out/$name.log" 2>&1; then
      echo "Mutant unexpectedly survived: $name"; exit 1
    fi
    grep -q '^\[FAIL\]' "$out/$name.log"
    echo "Rejected $name"
done
