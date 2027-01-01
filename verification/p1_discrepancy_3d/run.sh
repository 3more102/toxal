#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname "$0")/../.." && pwd)
cd "$root"
out=$1; opt=${2:-O2}
if [[ "$opt" != O1 && "$opt" != O2 ]]; then echo 'expected O1 or O2' >&2;exit 2;fi
if [[ -e "$out" ]]; then echo 'output directory exists' >&2;exit 2;fi
mkdir -p "$out";out=$(cd "$out" && pwd)
common=(-std=c++20 "-$opt" -Wall -Wextra -Wpedantic -Wconversion -Wshadow -Iinclude -Isrc/fem -Itests)
sources=(src/fem/p1_discrepancy_3d.cpp src/fem/mesh3d.cpp src/fem/conductivity_3d.cpp)
# Build the implementation and actual inherited native modules once.
objs=()
for f in "${sources[@]}";do
 obj="$out/$(basename "$f" .cpp).o"; "${CXX:-c++}" "${common[@]}" -c "$f" -o "$obj";objs+=("$obj")
done
"${CXX:-c++}" "${common[@]}" tests/test_main.cpp tests/test_p1_discrepancy_3d.cpp "${objs[@]}" -o "$out/tests"
"$out/tests" | tee "$out/tests.log"
"${CXX:-c++}" "${common[@]}" verification/p1_discrepancy_3d/driver.cpp "${objs[@]}" -o "$out/driver"
python3 verification/p1_discrepancy_3d/verify.py "$out/driver" "$out/reference"
"${CXX:-c++}" "${common[@]}" verification/p1_discrepancy_3d/baseline_driver.cpp src/fem/error_norms_3d.cpp src/fem/tetrahedron_h1.cpp "${objs[@]}" -o "$out/baseline-driver"
"$out/baseline-driver" | tee "$out/baseline.log"
if [[ "${TOXAL_BENCHMARK_P1:-0}" == 1 ]]; then
 "${CXX:-c++}" "${common[@]}" verification/p1_discrepancy_3d/benchmark.cpp src/fem/error_norms_3d.cpp src/fem/tetrahedron_h1.cpp "${objs[@]}" -o "$out/benchmark"
 "$out/benchmark" | tee "$out/benchmark.csv"
fi
