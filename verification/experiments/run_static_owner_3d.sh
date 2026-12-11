#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 3 && $# != 4 ]]; then
    echo "Usage: $0 PARENT_CHECKOUT CANDIDATE_CHECKOUT NEW_OUTPUT_DIRECTORY [LINUX_VA_CAP_MIB]" >&2
    exit 2
fi
before=$(realpath -e "$1")
after=$(realpath -e "$2")
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
cap=${4:-}
if [[ -n "$cap" && ! "$cap" =~ ^[1-9][0-9]{1,5}$ ]]; then echo 'Invalid limit' >&2; exit 2; fi
mkdir "$3"
cd "$3"
export TOXAL_STATIC_MATERIALS=1
for variant in before after; do
    root=${!variant}
    "${CXX:-c++}" -std=c++20 -O3 -DNDEBUG -I"$root/include" \
        "$here/verify_main_dynamic_capacity_3d.cpp" "$root/build/libtoxal_core.a" -o "$variant"
    "./$variant" 100000000 moving huge "$variant.trace" 2 --ledger "$variant.ledger" >"$variant.csv"
done
cmp before.trace after.trace
cmp before.ledger after.ledger
sha256sum after.trace after.ledger
if [[ -n "$cap" ]]; then
    (ulimit -v "$((cap*1024))"; ./after 100000000 moving huge capped.trace 2 --ledger capped.ledger) >capped.csv
    cmp after.trace capped.trace
    cmp after.ledger capped.ledger
    rc=0
    (ulimit -v "$((cap*1024))"; ./before 100000000 moving huge parent-limit.trace 2 --ledger parent-limit.ledger) \
        >parent-limit.csv 2>parent-limit.err || rc=$?
    if [[ $rc == 1 ]]; then
        grep -Fx 'std::bad_alloc' parent-limit.err
        frame=$((129*129*65*8))
        bytes=$(wc -c <parent-limit.trace)
        [[ "$bytes" == 0 || "$bytes" == "$frame" || "$bytes" == "$((2*frame))" ]]
        if [[ $bytes != 0 ]]; then cmp -n "$bytes" parent-limit.trace capped.trace; fi
    elif [[ $rc == 0 ]]; then
        cmp parent-limit.trace capped.trace
        cmp parent-limit.ledger capped.ledger
    else
        exit "$rc"
    fi
    printf 'Equal-cap parent exit code: %d\n' "$rc"
fi
python3 - <<'PY'
import csv
a,b=(next(csv.reader(open(f"{name}.csv"))) for name in ("before","after"))
assert a[:-3]==b[:-3] and b[:5]==["6291456","100000000","moving","pass","3"], (a,b)
assert float(b[7])<=2e-7 and float(b[10])<=1e-6 and float(b[13])<=1e-6
for case,row in (("parent",a),("candidate",b)):
    print(case, "solver seconds, RSS KiB, virtual KiB:", *row[-3:])
PY

if [[ "${TOXAL_STATIC_ROLLING:-0}" == 1 ]]; then
    (
        if [[ -n "$cap" ]]; then ulimit -v "$((cap*1024))"; fi
        ./after 100000000 moving huge rolling.trace 8 --ledger rolling.ledger
    ) >rolling.csv
    grep -q '^6291456,100000000,moving,pass,9,' rolling.csv
    cmp -n "$(wc -c <after.trace)" after.trace rolling.trace
    cmp -n "$(wc -c <after.ledger)" after.ledger rolling.ledger
    [[ "$(wc -l <rolling.ledger)" == 8 ]]
    sha256sum rolling.trace rolling.ledger
    cat rolling.csv
fi
