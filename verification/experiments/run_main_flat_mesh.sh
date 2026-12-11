#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 4 ]]; then
    echo "Usage: $0 PREVIOUS_CHECKOUT CANDIDATE_CHECKOUT CHECKPOINT NEW_OUTPUT_DIRECTORY" >&2
    exit 2
fi
prev=$(realpath -e "$1")
candidate=$(realpath -e "$2")
checkpoint=$(realpath -e "$3")
source_root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mkdir "$4"
cd "$4"
for variant in prev candidate; do
    "${CXX:-c++}" -O3 -DNDEBUG -std=c++20 -I"$prev/include" \
        "$source_root/verify_main_flat_mesh_3d.cpp" \
        "${!variant}/build/libtoxal_core.a" -o "mesh.$variant"
    "${CXX:-c++}" -O3 -DNDEBUG -std=c++20 -I"$prev/include" \
        "$source_root/verify_main_mixed_film_scale_3d.cpp" \
        "${!variant}/build/libtoxal_core.a" -o "solver.$variant"
done
for sample in 1 2; do
    if [[ $sample == 1 ]]; then order=(prev candidate); else order=(candidate prev); fi
    for variant in "${order[@]}"; do
        "./mesh.$variant" "mesh.$variant.$sample.trace" > "mesh.$variant.$sample.csv"
        "./solver.$variant" mixed-mega "rewrite.$variant.$sample.chk" --rewrite "$checkpoint" \
            >"rewrite.$variant.$sample.csv"
        cmp "$checkpoint" "rewrite.$variant.$sample.chk"
    done
    cmp "mesh.prev.1.trace" "mesh.prev.$sample.trace"
    cmp "mesh.prev.1.trace" "mesh.candidate.$sample.trace"
done
# Verify downstream operation in fresh processes under an identical VM budget.
cap=800
(ulimit -v "$((cap*1024))"; ./solver.candidate mixed-mega rewrite.candidate.cap.chk --rewrite "$checkpoint") \
    >rewrite.candidate.cap.csv 2>rewrite.candidate.cap.err
cmp "$checkpoint" rewrite.candidate.cap.chk
rc=0
(ulimit -v "$((cap*1024))"; ./solver.prev mixed-mega rewrite.prev.cap.chk --rewrite "$checkpoint") \
    >rewrite.prev.cap.csv 2>rewrite.prev.cap.err || rc=$?
[[ $rc == 1 && ! -s rewrite.prev.cap.chk ]]
grep -Fx 'std::bad_alloc' rewrite.prev.cap.err

for variant in prev candidate; do
    "./solver.$variant" mixed-mega "solve.$variant.trace" > "solve.$variant.csv"
    rc=0
    "./solver.$variant" mixed-mega "bad-geometry.$variant.trace" --wrong-coordinates "$checkpoint" \
        >"bad-geometry.$variant.csv" 2>"bad-geometry.$variant.err" || rc=$?
    [[ $rc == 1 && ! -e bad-geometry.$variant.trace ]]
    grep -Fx '3D thermal checkpoint mesh coordinates mismatch.' "bad-geometry.$variant.err"
done
cmp solve.prev.trace solve.candidate.trace
sha256sum mesh.candidate.1.trace solve.candidate.trace rewrite.candidate.cap.chk

# Replace only the last tetrahedron by a permuted first cell. The
# duplicate is rejected without opening a boundary trace.
for variant in prev candidate; do
    rc=0
    "./mesh.$variant" "duplicate.$variant.trace" --duplicate \
        >"duplicate.$variant.csv" 2>"duplicate.$variant.err" || rc=$?
    [[ $rc == 1 && ! -e duplicate.$variant.trace ]]
    grep -Fx 'Mesh contains a duplicate tetrahedron.' "duplicate.$variant.err"
done
