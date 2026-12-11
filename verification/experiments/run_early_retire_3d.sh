#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 4 ]]; then
    echo "Usage: $0 PARENT_CHECKOUT CANDIDATE_CHECKOUT NEW_OUTPUT_DIRECTORY LINUX_VA_CAP_MIB" >&2
    exit 2
fi
before=$(realpath -e "$1")
after=$(realpath -e "$2")
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
cap=$4
[[ "$cap" =~ ^[1-9][0-9]{1,5}$ ]] || { echo 'Invalid Linux address-space limit' >&2; exit 2; }
mkdir "$3"
cd "$3"
for variant in before after; do
    root=${!variant}
    "${CXX:-c++}" -std=c++20 -O3 -DNDEBUG -I"$root/include" \
        "$here/verify_main_dynamic_capacity_3d.cpp" "$root/build/libtoxal_core.a" -o "$variant"
done
# Not concurrent: the reference can approach the available memory limit.
(ulimit -v $((8000*1024)); ./before 100000000 moving stretch reference.trace) >reference.csv
(ulimit -v "$((cap*1024))"; ./after 100000000 moving stretch candidate.trace) >candidate.csv
cmp reference.trace candidate.trace
rc=0
(ulimit -v "$((cap*1024))"; ./before 100000000 moving stretch same-cap.trace) \
    >same-cap.csv 2>same-cap.err || rc=$?
if [[ "$rc" == 1 ]]; then
    grep -Fx 'std::bad_alloc' same-cap.err
    frame=$((129*129*193*8))
    bytes=$(wc -c <same-cap.trace)
    [[ "$bytes" == 0 || "$bytes" == "$frame" || "$bytes" == "$((2*frame))" ]]
    if [[ "$bytes" != 0 ]]; then cmp -n "$bytes" same-cap.trace candidate.trace; fi
elif [[ "$rc" == 0 ]]; then
    cmp same-cap.trace candidate.trace
else
    exit "$rc"
fi
printf 'Equal-cap parent exit code: %s\n' "$rc"
sha256sum candidate.trace
python3 - <<'PY'
import csv
a,b=(next(csv.reader(open(f"{name}.csv"))) for name in ("reference","candidate"))
assert a[:-3]==b[:-3] and b[:5]==["18874368","100000000","moving","pass","3"], (a,b)
assert float(b[7])<=2e-7 and float(b[10])<=1e-6 and float(b[13])<=1e-6
for case,row in (("parent",a),("candidate",b)):
    print(case, "solver seconds, RSS KiB, virtual KiB:", *row[-3:])
PY

if [[ "${TOXAL_EARLY_RETIRE_CHECK_MIXED:-0}" == 1 ]]; then
    for variant in before after; do
        root=${!variant}
        "${CXX:-c++}" -std=c++20 -O3 -DNDEBUG -I"$root/include" \
            "$here/verify_main_mixed_film_scale_3d.cpp" "$root/build/libtoxal_core.a" -o "mixed.$variant"
    done
    ./mixed.before mixed-mega mixed.reference.trace >mixed.reference.csv
    (ulimit -v $((2000*1024)); ./mixed.after mixed-mega mixed.capped.trace) >mixed.capped.csv
    cmp mixed.reference.trace mixed.capped.trace
    rc=0
    (ulimit -v $((2000*1024)); ./mixed.before mixed-mega mixed.parent-limit.trace) \
        >mixed.parent-limit.csv 2>mixed.parent-limit.err || rc=$?
    if [[ "$rc" == 1 ]]; then
        grep -Fx 'std::bad_alloc' mixed.parent-limit.err
        bytes=$(wc -c <mixed.parent-limit.trace)
        if [[ "$bytes" != 0 ]]; then cmp -n "$bytes" mixed.parent-limit.trace mixed.capped.trace; fi
    elif [[ "$rc" == 0 ]]; then
        cmp mixed.parent-limit.trace mixed.capped.trace
    else
        exit "$rc"
    fi
    sha256sum mixed.capped.trace
    printf 'Mixed equal-cap parent exit code: %s\n' "$rc"
fi
