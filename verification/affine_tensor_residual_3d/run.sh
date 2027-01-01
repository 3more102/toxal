#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname "$0")/../.." && pwd)
cd "$root"
out=$1;opt=${2:-O2}
if [[ "$opt" != O1 && "$opt" != O2 ]];then echo "expected O1 or O2" >&2;exit 2;fi
if [[ -e "$out" ]];then echo "new directory required" >&2;exit 2;fi
mkdir -p "$out";out=$(cd "$out" && pwd)
flags=(-std=c++20 "-$opt" -Wall -Wextra -Wpedantic -Wconversion -Wshadow -ffunction-sections -fdata-sections -Iinclude -Isrc/fem -Itests)
sources=(src/fem/affine_tensor_residual_3d.cpp src/fem/mesh3d.cpp src/fem/conductivity_3d.cpp)
objs=()
for f in "${sources[@]}";do
 obj="$out/$(basename "$f" .cpp).o"; "${CXX:-c++}" "${flags[@]}" -c "$f" -o "$obj";objs+=("$obj")
done
"${CXX:-c++}" "${flags[@]}" -Wl,--gc-sections tests/test_main.cpp tests/test_affine_tensor_residual_3d.cpp "${objs[@]}" -o "$out/tests"
"$out/tests" | tee "$out/tests.log"
"${CXX:-c++}" "${flags[@]}" -Wl,--gc-sections verification/affine_tensor_residual_3d/driver.cpp "${objs[@]}" -o "$out/driver"
python3 verification/affine_tensor_residual_3d/verify.py "$out/driver" "$out/reference"
"${CXX:-c++}" "${flags[@]}" -Wl,--gc-sections verification/affine_tensor_residual_3d/manufactured.cpp "${objs[@]}" -o "$out/manufactured"
"$out/manufactured" | tee "$out/manufactured.csv"
cut -d, -f1-8 "$out/manufactured.csv" > "$out/manufactured-science.csv"
"${CXX:-c++}" "${flags[@]}" -Wl,--gc-sections verification/affine_tensor_residual_3d/baseline.cpp src/fem/residual_error_estimator_3d.cpp src/fem/interior_flux_jumps_3d.cpp src/fem/tetrahedron_h1.cpp "${objs[@]}" -o "$out/baseline"
"$out/baseline" | tee "$out/baseline.csv"
