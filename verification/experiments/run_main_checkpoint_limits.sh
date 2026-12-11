#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 4 ]]; then
    echo "Usage: $0 PREVIOUS_CHECKOUT CANDIDATE_CHECKOUT CHECKPOINT NEW_OUTPUT_DIRECTORY" >&2
    exit 2
fi
previous=$(realpath -e "$1")
candidate=$(realpath -e "$2")
checkpoint=$(realpath -e "$3")
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mkdir "$4"
cd "$4"
for v in previous candidate; do
    src=${!v}
    "${CXX:-c++}" -std=c++20 -Wall -Wextra -Wpedantic -O3 -DNDEBUG -I"$src/include" \
        "$here/verify_main_checkpoint_inspect_3d.cpp" "$src/build/libtoxal_core.a" -o "$v"
done
for sample in 1 2; do
    if [[ $sample == 1 ]]; then order=(previous candidate); else order=(candidate previous); fi
    for v in "${order[@]}"; do
        (ulimit -v $((2100*1024)); "./$v" "$checkpoint") >"read.$v.$sample.csv"
    done
    diff <(cut -d, -f1-4 read.previous."$sample".csv) <(cut -d, -f1-4 read.candidate."$sample".csv)
done
rc=0
./candidate "$checkpoint" --wrong-mesh >wrong-mesh.csv 2>wrong-mesh.err || rc=$?
[[ $rc == 1 && ! -s wrong-mesh.csv ]]
grep -Fx '3D thermal checkpoint mesh coordinates mismatch.' wrong-mesh.err
# Alter exactly one saved finite nodal temperature, with no change to file size.
# Native v1 checks grammar and mesh, not authenticity; a trusted sidecar
# is needed to detect this accidental corruption before handing it to it.
cp --reflink=auto "$checkpoint" finite-edit.chk
python3 - <<'PY'
with open("finite-edit.chk","r+b") as f:
    f.seek(-4096,2)
    start = f.tell()
    tail = f.read()
    lines = tail.splitlines(keepends=True)
    assert lines[-1] == b"end\n"
    line = lines[-2]
    offset = 1 if line.startswith(b"-") else 0
    assert 48 <= line[offset] <= 57
    f.seek(start + sum(map(len,lines[:-2])) + offset)
    f.write(b"7" if line[offset:offset+1] != b"7" else b"6")
PY
before=$(sha256sum "$checkpoint")
printf '%s  finite-edit.chk\n' "${before%% *}" >trusted.sha256
bad_hash=0
sha256sum --check trusted.sha256 >finite-edit.integrity 2>finite-edit.integrity.err || bad_hash=$?
[[ $bad_hash == 1 ]]
./candidate finite-edit.chk >finite-edit.native.csv
[[ $(cut -d, -f1-3 read.candidate.1.csv) == $(cut -d, -f1-3 finite-edit.native.csv) ]]
[[ $(cut -d, -f4 read.candidate.1.csv) != $(cut -d, -f4 finite-edit.native.csv) ]]
rm -- finite-edit.chk
