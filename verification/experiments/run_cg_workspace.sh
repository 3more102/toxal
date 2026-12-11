#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 3 ]]; then
    echo "Usage: $0 PARENT_CHECKOUT CANDIDATE_CHECKOUT NEW_OUTPUT_DIRECTORY" >&2
    exit 2
fi
parent=$(realpath -e "$1")
candidate=$(realpath -e "$2")
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mkdir "$3"
cd "$3"
for variant in parent candidate; do
    root=${!variant}
    "${CXX:-c++}" -std=c++20 -O3 -DNDEBUG -I"$root/include" \
        "$here/verify_cg_workspace.cpp" "$root/build/libtoxal_core.a" -o "cg.$variant"
    "./cg.$variant" 256 "${TOXAL_CG_REPEATS:-8}" "$variant.trace" >"$variant.csv"
done
cmp parent.trace candidate.trace
sha256sum candidate.trace
python3 - <<'PY'
import csv
from pathlib import Path
a,b=(list(csv.DictReader(Path(f"{k}.csv").open())) for k in ("parent","candidate"))
assert len(a)==len(b)==3
for old,new in zip(a,b):
    for key in ("mode","unknowns","repetitions","success_iterations","max_solution_error","independent_residual"):
        assert old[key]==new[key], (key,old,new)
    repeats=int(new["repetitions"])
    assert int(new["large_allocations"]) <= 5*repeats < int(old["large_allocations"]), (old,new)
    print(new["mode"], "large allocations:", old["large_allocations"], "→", new["large_allocations"])
PY
