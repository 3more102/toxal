#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname "$0")/../.." && pwd)
cd "$root"
out=$1; opt=${2:-O2}
if [[ "$opt" != O1 && "$opt" != O2 ]]; then echo "expected O1 or O2" >&2;exit 2;fi
if [[ -e "$out" ]];then echo "new directory required" >&2;exit 2;fi
mkdir -p "$out";out=$(cd "$out" && pwd)
flags=(-std=c++20 "-$opt" -Wall -Wextra -Wpedantic -Wconversion -Wshadow -Iinclude -Isrc/fem -Itests)
sources=(src/fem/rt1_constitutive_gap_3d.cpp src/fem/rt1_flux_3d.cpp src/fem/mesh3d.cpp src/fem/conductivity_3d.cpp)
objs=()
for f in "${sources[@]}";do
 obj="$out/$(basename "$f" .cpp).o"; "${CXX:-c++}" "${flags[@]}" -c "$f" -o "$obj";objs+=("$obj")
done
"${CXX:-c++}" "${flags[@]}" tests/test_main.cpp tests/test_rt1_flux_3d.cpp tests/test_rt1_constitutive_gap_3d.cpp "${objs[@]}" -o "$out/tests"
"$out/tests" | tee "$out/tests.log"
"${CXX:-c++}" "${flags[@]}" verification/rt1_gap_3d/driver.cpp "${objs[@]}" -o "$out/driver"
python3 verification/rt1_gap_3d/verify.py "$out/driver" "$out/reference"
"${CXX:-c++}" "${flags[@]}" verification/rt1_gap_3d/reconstruction.cpp "${objs[@]}" -o "$out/reconstruction"
"$out/reconstruction" | tee "$out/reconstruction.csv"
# Exclude hardware/host-dependent timings from deterministic scientific comparisons.
cut -d, -f1-9 "$out/reconstruction.csv" > "$out/reconstruction-science.csv"
