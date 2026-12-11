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
        "$source_root/verify_main_mixed_film_scale_3d.cpp" \
        "${!variant}/build/libtoxal_core.a" -o "$variant"
done

./candidate mixed-mega continuous.trace > continuous.csv
./candidate mixed-mega first.trace --save original.checkpoint > first.csv
./candidate mixed-mega resumed.trace --resume original.checkpoint > resumed.csv
python3 - <<'PY'
from pathlib import Path
import struct
whole, first, second=(Path(n+'.trace').read_bytes() for n in ('continuous','first','resumed'))
frame_no,t,n=struct.unpack_from('<QdQ',whole)
assert (frame_no,t,n)==(0,.25,815409)
f=24+8*n
d=72   # Original nine binary64-sized diagnostic scalars per step.
assert len(whole)==3*f+2*d and len(first)==len(second)==2*f+d
assert first==whole[:2*f]+whole[3*f:3*f+d], 'pre-checkpoint field or diagnostic differs'
assert second==whole[f:3*f]+whole[-d:], 'resumed field or diagnostic differs'
PY
[[ ! -e original.checkpoint.partial ]]

# These independent processes load the exact saved field, then reserialize
# it with the old or new writer. Alternate order to make host noise visible.
for sample in 1 2; do
    if [[ $sample == 1 ]]; then order=(previous candidate); else order=(candidate previous); fi
    for variant in "${order[@]}"; do
        "./$variant" mixed-mega "$variant.$sample.checkpoint" --rewrite original.checkpoint \
            >"$variant.$sample.rewrite.csv"
        cmp original.checkpoint "$variant.$sample.checkpoint"
    done
done

python3 - <<'PY'
import mmap, shutil
shutil.copyfile('original.checkpoint','truncated.checkpoint')
with open('truncated.checkpoint','r+b') as f:
    f.seek(-4,2)
    assert f.read()==b'end\n'
    f.truncate(f.tell()-4)
shutil.copyfile('original.checkpoint','trailing.checkpoint')
with open('trailing.checkpoint','ab') as f:
    f.write(b'unexpected\n')
for name in ('nonfinite','finite-edit'):
    shutil.copyfile('original.checkpoint',name+'.checkpoint')
    with open(name+'.checkpoint','r+b') as f, mmap.mmap(f.fileno(),0) as m:
        assert m[-5:]==b'\nend\n'
        first=m.rfind(b'\n',len(m)-128,len(m)-5)+1
        assert m[first:first+1] in (b'2',b'3')
        if name=='nonfinite':
            m[first:len(m)-5]=b' '*(len(m)-5-first-3)+b'nan'
        else:
            m[first:first+1]=b'4'
PY
reject() {
    local name=$1 mode=$2 source=$3 message=$4
    local rc=0
    ./candidate mixed-mega "$name.trace" "$mode" "$source" >"$name.csv" 2>"$name.err" || rc=$?
    [[ $rc == 1 && ! -e $name.trace ]]
    grep -Fx "$message" "$name.err"
}
reject truncated --resume truncated.checkpoint 'Invalid 3D thermal checkpoint: expected end'
reject trailing --resume trailing.checkpoint '3D thermal checkpoint has trailing data.'
reject nonfinite --resume nonfinite.checkpoint 'Non-finite 3D thermal checkpoint temperature'
reject geometry --wrong-coordinates original.checkpoint '3D thermal checkpoint mesh coordinates mismatch.'
reject connectivity --wrong-connectivity original.checkpoint '3D thermal checkpoint mesh connectivity mismatch.'
./candidate mixed-mega unused --inspect original.checkpoint > original.inspect.csv
./candidate mixed-mega unused --inspect finite-edit.checkpoint > finite-edit.inspect.csv
python3 - <<'PY'
import csv
def read(case):
    with open(f'{case}.inspect.csv',newline='') as f: return next(csv.DictReader(f))
a,b=read('original'),read('finite-edit')
assert a['time']==b['time'] and a['nodes']==b['nodes']
assert a['first_K']==b['first_K'] and a['last_K']!=b['last_K']
PY
sha256sum original.checkpoint resumed.trace
digest=$(sha256sum original.checkpoint)
digest=${digest%% *}
printf '%s  finite-edit.checkpoint\n' "$digest" > finite-edit.expected.sha256
if sha256sum --status -c finite-edit.expected.sha256; then
    echo "A parseable edit unexpectedly matched the original file digest" >&2
    exit 1
fi
