#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname "$0")/../.." && pwd);cd "$root"
out=$1;opt=${2:-O2}
[[ "$opt" == O1 || "$opt" == O2 ]] || { echo "expected O1 or O2" >&2;exit 2; }
[[ ! -e "$out" ]] || { echo "new output directory required" >&2;exit 2; }
mkdir -p "$out";out=$(cd "$out" && pwd)
flags=(-std=c++20 "-$opt" -Wall -Wextra -Wpedantic -Wconversion -Wshadow -Iinclude -Itests)
objs=()
for f in src/fem/affine_robin_operator_3d.cpp src/fem/mesh3d.cpp;do
 obj="$out/$(basename "$f" .cpp).o";"${CXX:-c++}" "${flags[@]}" -c "$f" -o "$obj";objs+=("$obj")
done
"${CXX:-c++}" "${flags[@]}" tests/test_main.cpp tests/test_affine_robin_operator_3d.cpp "${objs[@]}" -o "$out/tests"
"$out/tests" | tee "$out/tests.log"
"${CXX:-c++}" "${flags[@]}" verification/affine_robin_3d/driver.cpp "${objs[@]}" -o "$out/driver"
python3 verification/affine_robin_3d/verify.py "$out/driver" "$out/reference"
"${CXX:-c++}" "${flags[@]}" verification/affine_robin_3d/boundary.cpp "${objs[@]}" -o "$out/boundary"
"$out/boundary" | tee "$out/boundary.csv"
head -n4 "$out/boundary.csv" > "$out/baseline.csv"
tail -n+5 "$out/boundary.csv" | cut -d, -f1-8 > "$out/boundary-science.csv"
