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
[[ "$cap" =~ ^[1-9][0-9]{1,5}$ ]] || { echo 'Invalid virtual limit' >&2; exit 2; }
mkdir "$3"
cd "$3"
for variant in before after; do
    root=${!variant}
    for spec in "heat:verify_main_dynamic_capacity_3d" "mix:verify_main_mixed_film_scale_3d" \
        "adaptive:verify_main_shared_material_adaptive_3d"; do
        "${CXX:-c++}" -std=c++20 -O3 -DNDEBUG -I"$root/include" "$here/${spec#*:}.cpp" \
            "$root/build/libtoxal_core.a" -o "${spec%:*}.$variant"
    done
done
# Keep large processes sequential. The reference is known to fit at 8000 MiB.
(ulimit -v $((8000*1024)); ./heat.before 100000000 moving extreme reference.trace) > reference.csv
(ulimit -v "$((cap*1024))"; ./heat.after 100000000 moving extreme capped.trace) > capped.csv
cmp reference.trace capped.trace
rc=0
(ulimit -v "$((cap*1024))"; ./heat.before 100000000 moving extreme parent-limit.trace) \
    >parent-limit.csv 2>parent-limit.err || rc=$?
if [[ $rc == 1 ]]; then
    grep -Fx 'std::bad_alloc' parent-limit.err
    frame=$((129*129*161*8))
    bytes=$(wc -c <parent-limit.trace)
    [[ "$bytes" == 0 || "$bytes" == "$frame" || "$bytes" == "$((2*frame))" ]]
    if [[ "$bytes" != 0 ]]; then cmp -n "$bytes" parent-limit.trace capped.trace; fi
elif [[ $rc == 0 ]]; then
    cmp parent-limit.trace capped.trace
else
    exit "$rc"
fi
./heat.before 100000000 moving wide checkpoint-reference.trace 2 --save \
    fault-input.chk checkpoint-reference.ledger 1 >checkpoint-reference.csv
for variant in before after; do
    "./mix.$variant" mixed-mega "mix.$variant.trace" >"mix.$variant.csv"
    "./adaptive.$variant" "adaptive.$variant.trace" >"adaptive.$variant.csv"
    "./heat.$variant" 100000000 moving wide "fault.$variant.trace" 1 --fault fault-input.chk \
        "fault.$variant.ledger" >"fault.$variant.csv" 2>"fault.$variant.err"
done
for type in mix adaptive fault; do
    cmp "$type.before.trace" "$type.after.trace"
done
cmp adaptive.before.csv adaptive.after.csv
cmp fault.before.csv fault.after.csv
cmp fault.before.ledger fault.after.ledger
grep -Fx 'capacity_reject,786432,3145728,1' fault.after.csv
"${CXX:-c++}" -std=c++20 -O3 -DNDEBUG -I"$after/include" \
    "$here/verify_streamed_rhs_allocations.cpp" "$after/build/libtoxal_core.a" -o alloc
./alloc full alloc.full.trace >alloc.full.csv
./alloc stream alloc.stream.trace >alloc.stream.csv
cmp alloc.full.trace alloc.stream.trace
sha256sum capped.trace mix.after.trace adaptive.after.trace fault.after.trace alloc.stream.trace
python3 - <<'PY'
import csv
a,b=(next(csv.reader(open(f"{p}.csv"))) for p in ("reference","capped"))
assert a[:-3]==b[:-3] and b[:5]==["15728640","100000000","moving","pass","3"], (a,b)
assert float(b[7])<=2e-7 and float(b[10])<=1e-6 and float(b[13])<=1e-6
for name,row in (("reference",a),("capped",b)):
    print(name, "solver seconds, RSS KiB, virtual KiB:", *row[-3:])
PY
