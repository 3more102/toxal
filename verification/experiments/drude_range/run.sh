#!/usr/bin/env bash
set -euo pipefail
HERE=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd -- "$HERE/../../.." && pwd)
OUT=$(mkdir -p "$1" && cd "$1" && pwd)
git -C "$ROOT" show de2630cffea3aca83b1096e9d082f3f92775ffe1:src/physics/optics.cpp > "$OUT/baseline.cpp"
"${CXX:-c++}" -std=c++20 -O2 -I"$ROOT/include" "$OUT/baseline.cpp" "$HERE/driver.cpp" -o "$OUT/baseline"
for opt in 1 2; do
  "${CXX:-c++}" -std=c++20 -O"$opt" -I"$ROOT/include" "$ROOT/src/physics/optics.cpp" "$HERE/driver.cpp" -o "$OUT/candidate-o$opt"
  python3 "$HERE/oracle.py" "$OUT/baseline" "$OUT/candidate-o$opt" "$OUT/o$opt.csv"
done
cmp "$OUT/o1.csv" "$OUT/o2.csv"
"${CXX:-c++}" -std=c++20 -O2 -I"$ROOT/include" "$ROOT/src/physics/optics.cpp" "$ROOT/tests/test_optics_reference.cpp" -o "$OUT/reference"
"$OUT/reference"
