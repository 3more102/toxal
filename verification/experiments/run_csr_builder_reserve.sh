#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 3 ]]; then
    echo "Usage: $0 PARENT_CHECKOUT CANDIDATE_CHECKOUT NEW_OUTPUT_DIRECTORY" >&2
    exit 2
fi
before=$(realpath -e "$1")
after=$(realpath -e "$2")
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mkdir "$3"
cd "$3"
for variant in before after; do
    root=${!variant}
    "${CXX:-c++}" -std=c++20 -O3 -DNDEBUG -I"$root/include" -I"$root/src/linalg" \
        "$here/verify_csr_builder_reserve.cpp" "$root/build/libtoxal_core.a" -o "reserve.$variant"
    "./reserve.$variant" >"$variant.csv"
done
python3 - <<'PY'
import csv
from pathlib import Path
a,b=(next(csv.DictReader(Path(f"{v}.csv").open())) for v in ("before","after"))
for key in ("rows","nonzeros","fingerprint"):
    assert a[key]==b[key], (key,a,b)
assert int(b["large_allocations"])==3<int(a["large_allocations"]), (a,b)
assert int(b["large_bytes"])<int(a["large_bytes"]), (a,b)
for case,row in (("before",a),("after",b)):
    print(case,row)
PY

if [[ "${TOXAL_BUILDER_CHECK_STRETCH:-0}" == 1 ]]; then
    for variant in before after; do
        root=${!variant}
        "${CXX:-c++}" -std=c++20 -O3 -DNDEBUG -I"$root/include" \
            "$here/verify_main_dynamic_capacity_3d.cpp" "$root/build/libtoxal_core.a" -o "stretch.$variant"
    done
    (ulimit -v $((8000*1024)); ./stretch.after 100000000 moving stretch stretch.after.trace) \
        >stretch.after.csv
    grep -q '^18874368,100000000,moving,pass,3,' stretch.after.csv
    frame=$((129*129*193*8))
    [[ "$(wc -c <stretch.after.trace)" == "$((3*frame))" ]]
    rc=0
    (ulimit -v $((8000*1024)); ./stretch.before 100000000 moving stretch stretch.before.trace) \
        >stretch.before.csv 2>stretch.before.err || rc=$?
    if [[ $rc == 1 ]]; then
        grep -Fx 'std::bad_alloc' stretch.before.err
        bytes=$(wc -c <stretch.before.trace)
        [[ $bytes == 0 || $bytes == "$frame" || $bytes == "$((2*frame))" ]]
        if [[ $bytes != 0 ]]; then cmp -n "$bytes" stretch.before.trace stretch.after.trace; fi
    elif [[ $rc == 0 ]]; then
        cmp stretch.before.trace stretch.after.trace
    else
        exit "$rc"
    fi
    printf 'Parent exit code under stretch limit: %d\n' "$rc"
    sha256sum stretch.{before,after}.trace
    cat stretch.after.csv
fi
