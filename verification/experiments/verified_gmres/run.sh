#!/usr/bin/env bash
set -euo pipefail
# Use a complete configured/built Toxal SDK core or the exact in-tree archive.
# Example: bash run.sh /absolute/path/to/libtoxal_core.a /tmp/results
HERE=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd -- "$HERE/../../.." && pwd)
LIB=$(realpath "$1")
OUT=$(mkdir -p "$2" && cd "$2" && pwd)
"${CXX:-c++}" -std=c++20 -O2 -I"$ROOT/include" "$HERE/driver.cpp" "$LIB" -pthread -o "$OUT/driver"
"$OUT/driver" "$OUT"
python3 "$HERE/oracle.py" "$OUT"
