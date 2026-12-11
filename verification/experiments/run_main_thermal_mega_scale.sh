#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 3 ]]; then
    echo "Usage: $0 PREVIOUS_CHECKOUT CANDIDATE_CHECKOUT NEW_OUTPUT_DIRECTORY" >&2
    exit 2
fi
previous=$(realpath -e "$1")
candidate=$(realpath -e "$2")
source_root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mkdir "$3"
cd "$3"
for variant in previous candidate; do
    "${CXX:-c++}" -O3 -DNDEBUG -std=c++20 -I"$previous/include" \
        "$source_root/verify_main_static_stream_3d.cpp" \
        "${!variant}/build/libtoxal_core.a" -o "static.$variant"
    "${CXX:-c++}" -O3 -DNDEBUG -std=c++20 -I"$previous/include" \
        "$source_root/verify_main_mixed_film_scale_3d.cpp" \
        "${!variant}/build/libtoxal_core.a" -o "dynamic.$variant"
done
for type in static dynamic; do
    if [[ $type == static ]]; then args=(mega static solve); else args=(mixed-mega); fi
    for replicate in 1 2; do
        if [[ $replicate == 1 ]]; then order=(previous candidate); else order=(candidate previous); fi
        for variant in "${order[@]}"; do
            path="$type.$variant.$replicate"
            "./$type.$variant" "${args[@]}" "$path.trace" >"$path.csv" 2>"$path.err"
            tail -1 "$path.csv"
        done
        cmp "$type.previous.$replicate.trace" "$type.candidate.$replicate.trace"
        cmp "$type.previous.1.trace" "$type.candidate.$replicate.trace"
    done
    sha256sum "$type.candidate.1.trace"
done

# Derive a discriminating budget from the measured virtual peaks, not RSS.
for type in static dynamic; do
    if [[ $type == static ]]; then args=(mega static solve); else args=(mixed-mega); fi
    cap=$(python3 - "$type" <<'PY'
import csv, sys
kind = sys.argv[1]
def peak(variant, n):
    with open(f"{kind}.{variant}.{n}.csv", newline="") as f:
        return int(next(csv.DictReader(f))["peak_virtual_KiB"])
old = min(peak("previous", j) for j in (1, 2))
new = max(peak("candidate", j) for j in (1, 2))
# Use an integer-MiB cap strictly between both measurements.
limit = (old + new) // 2048
if not new < 1024*limit < old:
    raise SystemExit("No distinct virtual-space envelope for this run")
print(limit)
PY
)
    (ulimit -v "$((cap*1024))"; "./$type.candidate" "${args[@]}" "$type.candidate.cap.trace") \
        >"$type.candidate.cap.csv" 2>"$type.candidate.cap.err"
    cmp "$type.candidate.1.trace" "$type.candidate.cap.trace"
    rc=0
    (ulimit -v "$((cap*1024))"; "./$type.previous" "${args[@]}" "$type.previous.cap.trace") \
        >"$type.previous.cap.csv" 2>"$type.previous.cap.err" || rc=$?
    [[ $rc == 1 ]]
    grep -Fx 'std::bad_alloc' "$type.previous.cap.err"
    python3 - "$type.previous.cap.trace" "$type.previous.1.trace" <<'PY'
import os, struct, sys
n = os.stat(sys.argv[1]).st_size
with open(sys.argv[2], "rb") as f:
    frame_no, time_bits, nodes = struct.unpack("<QQQ", f.read(24))
assert frame_no == 0
assert n in (0, 24+8*nodes, 2*(24+8*nodes)), n
PY
    if [[ -s $type.previous.cap.trace ]]; then
        cmp -n "$(wc -c < "$type.previous.cap.trace")" "$type.previous.cap.trace" "$type.previous.1.trace"
    fi
    echo "$cap" >"$type.cap_mib"
done

for variant in previous candidate; do
    name="dynamic.$variant.fault"
    "./dynamic.$variant" mixed-mega "$name.trace" --fault >"$name.csv" 2>"$name.err"
    grep -Fx '1,2,4718592,18874368,Scalar 3D conductivity must be finite and positive.' "$name.csv"
    cmp -n "$(wc -c < "$name.trace")" "$name.trace" dynamic.candidate.1.trace
    name="static.$variant.fault"
    "./static.$variant" mega static fault "$name.trace" >"$name.csv" 2>"$name.err"
    grep -Fx '4718592,static,0,18874368,Transient 3D source must be finite.' "$name.csv"
    [[ ! -s $name.trace ]]
done
cmp dynamic.previous.fault.trace dynamic.candidate.fault.trace
