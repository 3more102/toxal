#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 3 && $# != 4 ]]; then
    echo "Usage: $0 PREVIOUS_CHECKOUT CANDIDATE_CHECKOUT NEW_OUTPUT_DIRECTORY [LINUX_VA_CAP_MIB]" >&2
    exit 2
fi
large_profile=${TOXAL_LARGE_PROFILE:-ultra}
[[ "$large_profile" == ultra || "$large_profile" == max ]]
frame=$((129*129*97*8))
if [[ "$large_profile" == max ]]; then frame=$((129*129*129*8)); fi
mixed_profile=${TOXAL_MIXED_PROFILE:-mixed-triple}
[[ "$mixed_profile" == mixed-triple || "$mixed_profile" == mixed-mega ]]
previous=$(realpath -e "$1")
candidate=$(realpath -e "$2")
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mkdir "$3"
cd "$3"
for version in previous candidate; do
    src=${!version}
    "${CXX:-c++}" -Wall -Wextra -Wpedantic -O3 -DNDEBUG -std=c++20 -I"$src/include" \
        "$here/verify_main_dynamic_capacity_3d.cpp" "$src/build/libtoxal_core.a" -o "ultra.$version"
    "${CXX:-c++}" -O3 -DNDEBUG -std=c++20 -I"$src/include" \
        "$here/verify_main_mixed_film_scale_3d.cpp" "$src/build/libtoxal_core.a" -o "mixed.$version"
done
# Each large process exits before starting the next.
for version in previous candidate; do
    "./ultra.$version" 100000000 moving "$large_profile" "ultra.$version.trace" >"ultra.$version.csv"
    "./mixed.$version" "$mixed_profile" "mixed.$version.trace" >"mixed.$version.csv"
    "./mixed.$version" mixed-base "fault.$version.trace" --fault >"fault.$version.csv"
done
for family in ultra mixed fault; do
    cmp "$family.previous.trace" "$family.candidate.trace"
    sha256sum "$family.candidate.trace"
done
cmp fault.previous.csv fault.candidate.csv
grep -Fx '1,2,786432,3145728,Scalar 3D conductivity must be finite and positive.' fault.candidate.csv
if [[ $# == 4 ]]; then
    limit=$4
    [[ "$limit" =~ ^[1-9][0-9]{1,5}$ ]]
    (ulimit -v "$((limit*1024))"; ./ultra.candidate 100000000 moving "$large_profile" cap.candidate.trace) \
        >cap.candidate.csv 2>cap.candidate.err
    cmp ultra.candidate.trace cap.candidate.trace
    rc=0
    (ulimit -v "$((limit*1024))"; ./ultra.previous 100000000 moving "$large_profile" cap.previous.trace) \
        >cap.previous.csv 2>cap.previous.err || rc=$?
    [[ $rc == 1 ]]
    grep -Fx 'std::bad_alloc' cap.previous.err
    bytes=$(wc -c <cap.previous.trace)
    [[ $bytes == 0 || $bytes == "$frame" || $bytes == "$((2*frame))" ]]
    if [[ $bytes != 0 ]]; then cmp -n "$bytes" cap.previous.trace ultra.candidate.trace; fi
fi
if [[ -n "${TOXAL_MIXED_VA_CAP_MIB:-}" ]]; then
    limit=$TOXAL_MIXED_VA_CAP_MIB
    [[ "$limit" =~ ^[1-9][0-9]{1,5}$ ]]
    (ulimit -v "$((limit*1024))"; ./mixed.candidate "$mixed_profile" mixed.cap.candidate.trace) \
        >mixed.cap.candidate.csv 2>mixed.cap.candidate.err
    cmp mixed.candidate.trace mixed.cap.candidate.trace
    rc=0
    (ulimit -v "$((limit*1024))"; ./mixed.previous "$mixed_profile" mixed.cap.previous.trace) \
        >mixed.cap.previous.csv 2>mixed.cap.previous.err || rc=$?
    [[ $rc == 1 ]]
    grep -Fx 'std::bad_alloc' mixed.cap.previous.err
    bytes=$(wc -c <mixed.cap.previous.trace)
    if [[ $bytes != 0 ]]; then cmp -n "$bytes" mixed.cap.previous.trace mixed.candidate.trace; fi
fi
if [[ "${TOXAL_CHECK_ADAPTIVE:-0}" == 1 ]]; then
    for variant in previous candidate; do
        src=${!variant}
        "${CXX:-c++}" -std=c++20 -O3 -DNDEBUG -Wall -Wextra -Wpedantic -I"$src/include" \
            "$here/verify_main_shared_material_adaptive_3d.cpp" "$src/build/libtoxal_core.a" -o "adaptive.$variant"
        "./adaptive.$variant" "adaptive.$variant.trace" >"adaptive.$variant.csv"
    done
    cmp adaptive.previous.trace adaptive.candidate.trace
    cmp adaptive.previous.csv adaptive.candidate.csv
    sha256sum adaptive.candidate.trace
fi
python3 - "$large_profile" <<'PY'
import csv
import sys
from pathlib import Path
a, b = [next(csv.reader(open(f"ultra.{k}.csv", newline=""))) for k in ("previous","candidate")]
assert len(a) == len(b) == 22
assert a[:-3] == b[:-3], (a,b)
elements, nz = ("12582912", 129) if sys.argv[1] == "max" else ("9437184", 97)
assert a[:5] == [elements, "100000000", "moving", "pass", "3"], a
assert float(a[7]) <= 2e-7 and float(a[10]) <= 1e-6 and float(a[13]) <= 1e-6, a
assert Path("ultra.candidate.trace").stat().st_size == 129*129*nz*8*3
for row in (a,b):
    print("solver seconds / RSS KiB / VmPeak KiB:", *row[-3:])
PY
