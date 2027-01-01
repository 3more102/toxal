#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/../../.." && pwd)
base=$(realpath "$1");out=$(realpath -m "$2")
mkdir -p "$out";cd "$root"
for name in wrong_local_value double_integrate nonlinear_conflict;do
 target=transient_heat_3d
 case "$name" in
  wrong_local_value) sed 's/problem.cell_affine_volumetric_capacity\[element\]\[i\]/problem.cell_affine_volumetric_capacity[element][0]/' src/fem/transient_heat_3d.cpp ;;
  double_integrate) sed 's/!nodal_capacity \&\& !cell_affine_capacity \&\& !interior_capacity/!nodal_capacity \&\& !interior_capacity/g' src/fem/transient_heat_3d.cpp ;;
  nonlinear_conflict) target=nonlinear_heat_step_3d;sed '/!base.cell_affine_volumetric_capacity.empty() ||/d' src/fem/nonlinear_heat_step_3d.cpp ;;
 esac > "$out/$name.cpp"
 g++ -std=c++20 -O1 -Iinclude -Isrc/fem -pthread -ffunction-sections -fdata-sections -c "$out/$name.cpp" -o "$out/$name.o"
 objects=()
 for s in "$base"/*.o;do if [[ $(basename "$s") != "$target.o" ]];then objects+=("$s");fi;done
 g++ -std=c++20 -O1 -Iinclude -Itests -pthread -Wl,--gc-sections tests/test_main.cpp tests/test_transient_cell_affine_capacity_3d.cpp "$out/$name.o" "${objects[@]}" -o "$out/$name"
 if "$out/$name" > "$out/$name.log" 2>&1;then echo "Mutant survived $name";exit 1;fi
 grep -q '^\[FAIL\]' "$out/$name.log"
 echo "Rejected $name"
done
