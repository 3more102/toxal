#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/../../.." && pwd)
base=$(realpath "$1");out=$(realpath -m "$2")
mkdir -p "$out";cd "$root"
for name in premature_half wrong_weight duplicate_allowed;do
 case "$name" in
  premature_half) sed 's/fine_nodal_load\[entries\[k\].fine\],0.5/fine_nodal_load[entries[k].fine]*0.5,1.0/' src/fem/refined_p1_dual_transfer.cpp ;;
  wrong_weight) sed 's/fine_nodal_load\[entries\[k\].fine\],0.5/fine_nodal_load[entries[k].fine],1.0/' src/fem/refined_p1_dual_transfer.cpp ;;
  duplicate_allowed) sed '/if(k>begin && entries\[k\].other==entries\[k-1U\].other)/,+1d' src/fem/refined_p1_dual_transfer.cpp ;;
 esac > "$out/$name.cpp"
 g++ -std=c++20 -O2 -Isrc/fem -Iinclude -c "$out/$name.cpp" -o "$out/$name.o"
 g++ -std=c++20 -O2 -Iinclude -Itests tests/test_main.cpp tests/test_refined_p1_dual_transfer.cpp "$out/$name.o" "$base"/{mesh_refinement_2d,mesh_refinement_3d,mesh2d,mesh3d}.o -o "$out/$name"
 if "$out/$name" > "$out/$name.log" 2>&1;then echo "Mutant survived $name";exit 1;fi
 grep -q '^\[FAIL\]' "$out/$name.log"
 echo "Rejected $name"
done
