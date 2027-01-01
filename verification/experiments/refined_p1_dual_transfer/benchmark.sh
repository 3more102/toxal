#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/../../.." && pwd)
base=$(realpath "$1")
cd "$root"
g++ -std=c++20 -O2 -Iinclude verification/experiments/refined_p1_dual_transfer/benchmark.cpp "$base/refined_p1_dual_transfer.o" -o "$base/benchmark"
"$base/benchmark"
