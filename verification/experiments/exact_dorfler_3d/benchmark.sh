#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/../../.." && pwd)
out=$(realpath "$1"); baseline=$(realpath "$2")
cd "$root"
g++ -std=c++20 -O2 -Iinclude -c "$baseline" -o "$out/baseline.o"
for mode in baseline mesh_refinement_3d;do
 g++ -std=c++20 -O2 -Iinclude verification/experiments/exact_dorfler_3d/benchmark.cpp \
 "$out/$mode.o" "$out/mesh3d.o" -o "$out/bench-$mode"
 "$out/bench-$mode" > "$out/bench-$mode.csv"
done
python3 - "$out" <<'PY'
import csv,sys
from pathlib import Path
p=Path(sys.argv[1])
a=list(csv.DictReader((p/'bench-baseline.csv').open()))
b=list(csv.DictReader((p/'bench-mesh_refinement_3d.csv').open()))
print('n,theta,baseline_median_ms,exact_median_ms,marked,hash')
for x,y in zip(a,b):
 assert all(x[k]==y[k] for k in ['n','theta','marked','hash'])
 print(','.join([x['n'],x['theta'],x['median_ms'],y['median_ms'],x['marked'],x['hash']]))
PY
