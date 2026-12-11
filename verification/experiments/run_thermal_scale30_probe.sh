#!/usr/bin/env bash
# Independently checked manufactured steps, not an endurance test.
set -euo pipefail
if [[ $# != 2 ]]; then
    echo "Usage: $0 BUILT_CHECKOUT NEW_OUTPUT_DIRECTORY" >&2
    exit 2
fi
build=$(realpath -e "$1")
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
cap=${TOXAL_SCALE_VA_CAP_MIB:-8800}
materials=${TOXAL_SCALE_CAPACITY:-dynamic}
steps=${TOXAL_SCALE_STEPS:-1}
early=${TOXAL_SCALE_EARLY_RELEASE:-0}
recovery=${TOXAL_SCALE_RECOVERY:-0}
checkpoint_store=${TOXAL_SCALE_CHECKPOINT_STORE:-}
archive=${TOXAL_SCALE_CORE_ARCHIVE:-"$build/build/libtoxal_core.a"}
[[ "$materials" == dynamic || "$materials" == static ]] || {
    echo 'TOXAL_SCALE_CAPACITY must be dynamic or static' >&2; exit 2;
}
[[ "$cap" =~ ^[1-9][0-9]{1,5}$ ]] || { echo 'Invalid virtual limit' >&2; exit 2; }
[[ "$steps" =~ ^[1-4]$ ]] || { echo 'TOXAL_SCALE_STEPS must be between 1 and 4' >&2; exit 2; }
[[ "$early" =~ ^[01]$ ]] || { echo 'TOXAL_SCALE_EARLY_RELEASE must be 0 or 1' >&2; exit 2; }
[[ "$recovery" =~ ^[01]$ ]] || { echo 'TOXAL_SCALE_RECOVERY must be 0 or 1' >&2; exit 2; }
if [[ -n "$checkpoint_store" && "$recovery" != 1 ]]; then
    echo 'An external checkpoint store requires recovery mode' >&2
    exit 2
fi
if [[ "$recovery" == 1 && ( "$steps" != 4 || "$materials" != dynamic || "$early" != 1 ) ]]; then
    echo '30M recovery requires four dynamic steps with early factor release' >&2
    exit 2
fi
[[ -r "$archive" ]] || { echo 'Missing Release static core' >&2; exit 2; }
archive=$(realpath -e "$archive")
frame=$((129*129*307*8))
cap_kib=$((1024*cap))
space=$((frame*(steps+1)+16*1024*1024))
recovery_compile=()
witness_args=(--ledger scale.ledger)
if [[ "$recovery" == 1 ]]; then
    nodes=$((frame/8))
    # Conservative maximum token width used by the native v2 ASCII writer
    # plus space for the two restart fields and the rejected-step prefix.
    checkpoint=$((100*nodes + 4*(${#nodes}+1)*30081024 + 4096))
    space=$((space+3*frame))
    if [[ -n "$checkpoint_store" ]]; then
        checkpoint_store=$(realpath -m -- "$checkpoint_store")
        raw_dir=$(realpath -m -- "$2")
        [[ "$checkpoint_store/" != "$raw_dir/"* && "$raw_dir/" != "$checkpoint_store/"* ]] || {
            echo 'Checkpoint and raw run directories must be separate' >&2
            exit 2
        }
        # The compressed stream has its own bounded disk budget.
        python3 - "$checkpoint_store" <<'PYCODE'
import os,shutil,sys
parent=os.path.dirname(sys.argv[1])
if shutil.disk_usage(parent).free < 528*1024*1024:
    raise SystemExit('Need 528 MiB in the external checkpoint store parent.')
PYCODE
    else
        # Allow small zstd overhead above a conservative native-size bound.
        space=$((space+checkpoint+16*1024*1024))
    fi
    recovery_compile=(-DTOXAL_WITNESS_CHECKPOINT_V2)
    command -v zstd >/dev/null || { echo 'Recovery requires zstd' >&2; exit 2; }
    witness_args=(--stream-save-v2 checkpoint.pipe scale.ledger 3)
fi
mkdir -- "$2"
cd -- "$2"
unset TOXAL_STATIC_MATERIALS TOXAL_CAPACITY_MEMORY_CSV TOXAL_CG_ITERATION_CAP \
    TOXAL_ENDURANCE_PROGRESS TOXAL_ENDURANCE_PHASES TOXAL_ENDURANCE_CG_TIMINGS TOXAL_ENDURANCE_MEMORY TOXAL_EARLY_RELEASE_IC0
if [[ "$early" == 1 ]]; then export TOXAL_EARLY_RELEASE_IC0=1; fi
if [[ "$materials" == static ]]; then export TOXAL_STATIC_MATERIALS=1; fi
printf 'cells=30081024\nsteps=%s\ncapacity=%s\ncap_mib=%s\nearly_release=%s\nrecovery=%s\nstarted=%s\n' \
    "$steps" "$materials" "$cap" "$early" "$recovery" "$(date -u +%FT%TZ)" >status.txt
phase=preflight
compressor=
finish() {
    local rc=$?
    trap - EXIT
    if [[ -n "$compressor" ]]; then
        kill "$compressor" 2>/dev/null || true
        wait "$compressor" 2>/dev/null || true
    fi
    if (( rc != 0 )); then
        printf 'failed_phase=%s\n' "$phase" >>status.txt
    fi
    printf 'exit_code=%s\nfinished=%s\n' "$rc" "$(date -u +%FT%TZ)" >>status.txt
    exit "$rc"
}
trap finish EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
python3 - "$space" <<'PY'
import shutil
import sys
need = int(sys.argv[1])
free = shutil.disk_usage(".").free
if free < need:
    raise SystemExit(f"Only {free} free bytes; need {need} bytes for scale evidence.")
PY
phase=build_witness
"${CXX:-c++}" -O3 -DNDEBUG -std=c++20 -DTOXAL_WITNESS_STREAM_STEP_LEDGER \
    -DTOXAL_WITNESS_PHASE_TIMINGS -DTOXAL_WITNESS_EARLY_RELEASE_IC0 "${recovery_compile[@]}" -I"$build/include" \
    "$here/verify_main_dynamic_capacity_3d.cpp" "$archive" -o solve
phase=solve
if [[ "$recovery" == 1 ]]; then
    mkfifo checkpoint.pipe
    if [[ -n "$checkpoint_store" ]]; then
        mkdir -- "$checkpoint_store"
        compressed_tmp="$checkpoint_store/state.chk.zst.tmp"
        # bash non-POSIX ulimit -f units are 1024 bytes.
        (ulimit -f $((512*1024)); exec zstd -q -1 -T1 -c <checkpoint.pipe >"$compressed_tmp") &
    else
        compressed_tmp=state.chk.zst.tmp
        (exec zstd -q -1 -T1 -c <checkpoint.pipe >"$compressed_tmp") &
    fi
    compressor=$!
fi
rc=0
(export TOXAL_ENDURANCE_PROGRESS=scale.progress TOXAL_ENDURANCE_MEMORY=scale.memory \
        TOXAL_ENDURANCE_PHASES=scale.phases TOXAL_ENDURANCE_CG_TIMINGS=scale.cg
 if [[ "$materials" == dynamic ]]; then export TOXAL_CAPACITY_MEMORY_CSV=scale.material_memory; fi
 ulimit -v "$cap_kib" && exec ./solve 100000000 moving scale30 scale.trace "$steps" "${witness_args[@]}"
) >scale.csv 2>scale.err || rc=$?
phase=audit
if (( rc != 0 )); then
    phase=solve
    [[ ! -s scale.err ]] || cat scale.err >&2
    exit "$rc"
fi
if [[ "$recovery" == 1 ]]; then
    phase=collect_checkpoint
    wait "$compressor"
    compressor=
    test -s "$compressed_tmp"
    if [[ -n "$checkpoint_store" ]]; then
        mv -- "$compressed_tmp" "$checkpoint_store/state.chk.zst"
        ln -s -- "$checkpoint_store/state.chk.zst" state.chk.zst
    else
        mv -- "$compressed_tmp" state.chk.zst
    fi
    rm -- checkpoint.pipe
    phase=audit
fi
python3 "$here/check_thermal_m1_progress.py" scale.progress scale.trace "$frame" \
    --steps "$steps" --minimum 0 --ledger scale.ledger --memory scale.memory --cap-kib "$cap_kib" \
    --phases scale.phases --cg scale.cg
grep -q "^30081024,100000000,moving,pass,$((steps+1))," scale.csv
sha256sum scale.trace scale.ledger
cat scale.csv
if (( steps == 1 )); then
    echo 'SCALE_PROBE_ONE_STEP_PASS' >>status.txt
else
    echo 'SCALE_PROBE_MULTI_STEP_PASS' >>status.txt
fi

if [[ "$recovery" == 1 ]]; then
    phase=recovery
    bash "$here/run_thermal_scale30_recovery.sh" "$PWD"
fi
