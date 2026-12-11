#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 3 && $# != 4 ]]; then
    echo "Usage: $0 PREVIOUS_CHECKOUT CANDIDATE_CHECKOUT NEW_OUTPUT_DIR [LINUX_VA_CAP_MIB]" >&2
    exit 2
fi
previous=$(realpath -e "$1")
candidate=$(realpath -e "$2")
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
cap=${4:-}
if [[ -n "$cap" && ! "$cap" =~ ^[1-9][0-9]{1,5}$ ]]; then
    echo "Invalid virtual address space limit in MiB" >&2
    exit 2
fi
mkdir "$3"
cd "$3"
for variant in previous candidate; do
    root=${!variant}
    "${CXX:-c++}" -std=c++20 -O3 -DNDEBUG -Wall -Wextra -Wpedantic -I"$root/include" \
        "$here/verify_main_dynamic_capacity_3d.cpp" "$root/build/libtoxal_core.a" -o "$variant"
    "${CXX:-c++}" -std=c++20 -O3 -DNDEBUG -Wall -Wextra -Wpedantic -I"$root/include" \
        "$here/verify_main_mixed_film_scale_3d.cpp" "$root/build/libtoxal_core.a" -o "mixed.$variant"
done
for variant in previous candidate; do
    "./$variant" 100000000 moving extreme "$variant.trace" >"$variant.csv"
    "./$variant" 10000 wrong wide "negative.$variant.trace" >"negative.$variant.csv"
    "./mixed.$variant" mixed-mega "mixed.$variant.trace" >"mixed.$variant.csv"
    "./mixed.$variant" mixed-base "fault.$variant.trace" --fault >"fault.$variant.csv"
done
cmp fault.previous.csv fault.candidate.csv
grep -Fx '1,2,786432,3145728,Scalar 3D conductivity must be finite and positive.' fault.candidate.csv
for profile in "" negative. mixed. fault.; do
    cmp "${profile}previous.trace" "${profile}candidate.trace"
    sha256sum "${profile}candidate.trace"
done
if [[ -n "$cap" ]]; then
    (ulimit -v "$((cap*1024))"; ./candidate 100000000 moving extreme capped.trace) >capped.csv
    cmp candidate.trace capped.trace
    rc=0
    (ulimit -v "$((cap*1024))"; ./previous 100000000 moving extreme rejected.trace) \
        >rejected.csv 2>rejected.err || rc=$?
    [[ "$rc" == 1 ]]
    grep -Fx 'std::bad_alloc' rejected.err
    frame=$((129*129*161*8))
    bytes=$(wc -c <rejected.trace)
    [[ "$bytes" == 0 || "$bytes" == "$frame" || "$bytes" == "$((2*frame))" ]]
    if [[ "$bytes" != 0 ]]; then cmp -n "$bytes" rejected.trace candidate.trace; fi
fi
python3 - <<'PY'
import csv
from pathlib import Path

def data(file):
    with open(file, newline="") as f:
        return next(csv.reader(f))

a, b = (data(f"{variant}.csv") for variant in ("previous", "candidate"))
assert len(a) == len(b) == 22 and a[:-3] == b[:-3], (a, b)
assert b[:5] == ["15728640", "100000000", "moving", "pass", "3"], b
assert float(b[7]) <= 2e-7 and float(b[10]) <= 1e-6 and float(b[13]) <= 1e-6, b
assert Path("candidate.trace").stat().st_size == 129*129*161*8*3
a_neg, b_neg = (data(f"negative.{variant}.csv") for variant in ("previous", "candidate"))
assert a_neg[:-3] == b_neg[:-3] and b_neg[3] == "physical_reject", (a_neg, b_neg)
assert float(b_neg[7]) > 0.1 and float(b_neg[13]) < 1e-6, b_neg
with open("mixed.candidate.csv", newline="") as f:
    mix = list(csv.reader(f))[1]
assert mix[0] == "4718592" and mix[2] == "3", mix
if Path("capped.csv").is_file():
    assert data("capped.csv")[:-3] == b[:-3]
for label, row in zip(("previous", "candidate"), (a, b)):
    print(f"{label}: seconds, peak RSS KiB, peak VM KiB:", *row[-3:])
PY
