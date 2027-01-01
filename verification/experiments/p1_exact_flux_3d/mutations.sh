#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/../../.." && pwd)
base=$(realpath "$1");out=$(realpath -m "$2")
mkdir -p "$out";cd "$root"
for name in rounded_difference rounded_mean dropped_xz;do
 case "$name" in
   rounded_difference) sed -e 's/gradient_sums\[axis\].add(nodal_values\[tetra\[local\]\],coefficient);/gradient_sums[axis].add(nodal_values[tetra[local]]-nodal_values[tetra[0]],coefficient);/' -e '/gradient_sums\[axis\].add(-nodal_values\[tetra\[0\]\],coefficient);/d' src/fem/p1_flux_3d.cpp ;;
   rounded_mean) sed -E 's/flux_sums\[([0-2])\].rounded\(shift\)/std::scalbn(flux_sums[\1].rounded(),-static_cast<int>(shift))/g' src/fem/p1_flux_3d.cpp ;;
   dropped_xz) sed 's/sums\[0\].add(-k.xz,g.z);/sums[0].add(0.,g.z);/' src/fem/p1_flux_3d.cpp ;;
 esac > "$out/$name.cpp"
 g++ -std=c++20 -O2 -Isrc/fem -Iinclude -Itests -c "$out/$name.cpp" -o "$out/$name.o"
 g++ -std=c++20 -O2 -Iinclude -Itests tests/test_main.cpp tests/test_p1_flux_3d.cpp tests/test_p1_exact_flux_3d.cpp \
 "$out/$name.o" "$base"/{conductivity_3d,tetrahedron_h1,mesh3d}.o -o "$out/$name"
 if "$out/$name" > "$out/$name.log" 2>&1; then
   echo "Mutant survived: $name";exit 1
 fi
 grep -q '^\[FAIL\]' "$out/$name.log"
 echo "Rejected $name"
done
