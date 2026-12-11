#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 4 ]]; then
    echo "Usage: $0 CHECKOUT BASELINE_TOXAL_CORE CANDIDATE_TOXAL_CORE NEW_OUTPUT_DIR" >&2
    exit 2
fi
ck=$(realpath -e "$1"); baseline=$(realpath -e "$2"); candidate=$(realpath -e "$3")
mkdir "$4"; cd "$4"
ex=$ck/verification/experiments
cpu=$(taskset -pc $$ | sed -E 's/.*: ([0-9]+).*/\1/')
[[ "$cpu" =~ ^[0-9]+$ ]]
for variant in baseline candidate; do
    c++ -O3 -DNDEBUG -std=c++20 -DTOXAL_WITNESS_STREAM_STEP_LEDGER \
        -DTOXAL_WITNESS_PHASE_TIMINGS -DTOXAL_WITNESS_EARLY_RELEASE_IC0 \
        -I"$ck/include" "$ex/verify_main_dynamic_capacity_3d.cpp" "${!variant}" -o "$variant"
done
export TOXAL_EARLY_RELEASE_IC0=1 LC_ALL=C
unset TOXAL_STATIC_MATERIALS TOXAL_CG_ITERATION_CAP TOXAL_CAPACITY_MEMORY_CSV
frame=$((65*65*33*8))
run() {
    local name=$1 label=$2
    (ulimit -v 1048576; env TOXAL_ENDURANCE_PROGRESS="$label.progress" TOXAL_ENDURANCE_MEMORY="$label.memory" \
        TOXAL_ENDURANCE_PHASES="$label.phases" TOXAL_ENDURANCE_CG_TIMINGS="$label.cg" \
        taskset -c "$cpu" "./$name" 100000000 moving wide "$label.trace" 2 --ledger "$label.ledger") >"$label.csv"
    python3 "$ex/check_thermal_m1_progress.py" "$label.progress" "$label.trace" "$frame" \
        --steps 2 --minimum 0 --ledger "$label.ledger" --memory "$label.memory" \
        --cap-kib 1048576 --phases "$label.phases" --cg "$label.cg" >>gate.log
    grep -q '^786432,100000000,moving,pass,3,' "$label.csv"
}
run baseline warm-baseline
run candidate warm-candidate
for rep in 1 2 3 4; do
    order='baseline candidate'
    if (( rep%2 == 0 )); then order='candidate baseline'; fi
    for variant in $order; do
        run "$variant" "$rep-$variant"
        cmp warm-baseline.trace "$rep-$variant.trace"
        cmp warm-baseline.ledger "$rep-$variant.ledger"
    done
done
python3 - <<'PY'
import csv, hashlib, json, statistics
from pathlib import Path
def rows(path):
    with Path(path).open() as f:
        return list(csv.DictReader(f))
result=[]
for i in range(1,5):
    pair=[]
    for v in ('baseline','candidate'):
        stem=f'{i}-{v}'
        progress=rows(stem+'.progress')
        assert progress[-1]['type']=='return'
        recorded=float(progress[-1]['solver_seconds'])
        pc=sum(float(r['preconditioner_s']) for r in rows(stem+'.cg'))
        rss=max(int(r['peak_rss_kib']) for r in rows(stem+'.memory'))
        pair.append(dict(solver_s=recorded,preconditioner_s=pc,peak_rss_kib=rss))
    result.append(dict(baseline=pair[0],candidate=pair[1]))
def reduction(key):
    return 100*statistics.median((r['baseline'][key]-r['candidate'][key])/r['baseline'][key] for r in result)
print(json.dumps(dict(tetrahedra=786432, steps=2, pairs=result,
    exact_field_sha256=hashlib.sha256(Path('warm-baseline.trace').read_bytes()).hexdigest(),
    exact_ledger_sha256=hashlib.sha256(Path('warm-baseline.ledger').read_bytes()).hexdigest(),
    solver_paired_median_reduction_pct=reduction('solver_s'),
    ic0_paired_median_reduction_pct=reduction('preconditioner_s')),indent=2))
PY
