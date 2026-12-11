#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 5 ]]; then
    echo "Usage: $0 BUILT_CHECKOUT V1_CHECKPOINT BASELINE_SUFFIX_TRACE BASELINE_SUFFIX_LEDGER NEW_OUTPUT_DIRECTORY" >&2
    exit 2
fi
checkout=$(realpath -e "$1")
source=$(realpath -e "$2")
trace=$(realpath -e "$3")
ledger=$(realpath -e "$4")
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mkdir "$5"
cd "$5"
"${CXX:-c++}" -std=c++20 -O3 -DNDEBUG -Wall -Wextra -Wpedantic -I"$checkout/include" \
    "$here/verify_main_checkpoint_v2_3d.cpp" "$checkout/build/libtoxal_core.a" -o inspect
"${CXX:-c++}" -std=c++20 -O3 -DNDEBUG -Wall -Wextra -Wpedantic -DTOXAL_WITNESS_CHECKPOINT_V2 -I"$checkout/include" \
    "$here/verify_main_dynamic_capacity_3d.cpp" "$checkout/build/libtoxal_core.a" -o solve
io() (ulimit -v $((2100*1024)); exec ./inspect "$@")
io "$source" --to-v2 state.v2.chk >to-v2.csv
io state.v2.chk --verified >verified.csv
io state.v2.chk --to-v1 back.v1.chk >to-v1.csv
cmp "$source" back.v1.chk
rm -- back.v1.chk
rc=0
io "$source" --verified >downgrade.csv 2>downgrade.err || rc=$?
[[ $rc == 1 && ! -s downgrade.csv ]]
grep -Fx 'Verified 3D thermal checkpoint requires v2 CRC-64.' downgrade.err

cp --reflink=auto state.v2.chk finite-edit.chk
python3 - <<'PY'
with open("finite-edit.chk","r+b") as f:
    f.seek(-4096,2)
    start=f.tell()
    lines=f.read().splitlines(keepends=True)
    assert lines[-1]==b"end\n" and lines[-2].startswith(b"crc64 ")
    last=lines[-3]
    offset=1 if last.startswith(b"-") else 0
    assert 48<=last[offset]<=57
    f.seek(start+sum(map(len,lines[:-3]))+offset)
    f.write(b"7" if last[offset:offset+1]!=b"7" else b"6")
PY
rc=0
io finite-edit.chk --verified >finite-edit.csv 2>finite-edit.err || rc=$?
[[ $rc == 1 && ! -s finite-edit.csv ]]
grep -Fx '3D thermal checkpoint CRC-64 mismatch.' finite-edit.err
rm -- finite-edit.chk

(ulimit -v $((5500*1024)); ./solve 100000000 moving max replay.trace 1 --resume-v2 state.v2.chk replay.ledger) >replay.csv
cmp -n "$(wc -c <replay.trace)" replay.trace "$trace"
head -1 "$ledger" | cmp - replay.ledger
sha256sum state.v2.chk replay.trace
