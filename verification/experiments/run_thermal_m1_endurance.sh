#!/usr/bin/env bash
set -euo pipefail
[[ $# == 2 ]] || { echo "Usage: $0 BUILT_CHECKOUT NEW_OUTPUT_DIRECTORY" >&2; exit 2; }
build=$(realpath -e "$1")
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
archive=${TOXAL_M1_CORE_ARCHIVE:-"$build/build/libtoxal_core.a"}
[[ -r "$archive" ]] || { echo "Build a Linux Release static toxal_core first: $archive" >&2; exit 2; }
archive=$(realpath -e "$archive")
profile=frontier; cells=20447232; frame=$((129*129*209*8)); steps=18; split=16; minimum=3600
mode=${TOXAL_M1_MODE-full}
if [[ ${TOXAL_M1_SMOKE+x} ]]; then
    [[ ! ${TOXAL_M1_MODE+x} ]] || { echo 'Set only one M1 mode selector' >&2; exit 2; }
    case "$TOXAL_M1_SMOKE" in
        0) mode=full ;;
        1) mode=smoke ;;
        *) echo 'TOXAL_M1_SMOKE must be 0 or 1' >&2; exit 2 ;;
    esac
fi
case "$mode" in
    full) space_mib=1536; pass_marker=M1_VERIFICATION_PASS ;;
    half-hour)
        steps=18; split=16; minimum=1800
        space_mib=1536; pass_marker=HALF_HOUR_VERIFICATION_PASS ;;
    smoke)
        profile=wide; cells=786432; frame=$((65*65*33*8)); steps=4; split=2; minimum=0
        space_mib=128; pass_marker=SMOKE_OK_ONLY ;;
    frontier-replay)
        steps=2; split=1; minimum=0
        space_mib=1152; pass_marker=FRONTIER_REPLAY_ONLY ;;
    frontier-stability)
        steps=4; split=3; minimum=0
        space_mib=1280; pass_marker=FRONTIER_STABILITY_ONLY ;;
    *) echo 'Unknown TOXAL_M1_MODE: use full, half-hour, smoke, frontier-replay, or frontier-stability' >&2; exit 2 ;;
esac
# Faster hosts can need more accepted steps to cross the same hour gate.
# Diagnostic modes must never inherit this knob or claim the full gate.
if [[ ${TOXAL_M1_FULL_STEPS+x} ]]; then
    [[ "$mode" == full && "$TOXAL_M1_FULL_STEPS" =~ ^[1-9][0-9]$ ]] ||
        { echo 'Full step override requires full mode and 12–48 steps' >&2; exit 2; }
    steps=$TOXAL_M1_FULL_STEPS
    (( steps >= 12 && steps <= 48 )) ||
        { echo 'Full step override requires 12–48 steps' >&2; exit 2; }
    split=$((steps-2))
    if (( steps > 18 )); then
        space_mib=$((space_mib + ((steps-18)*frame+1048575)/1048576))
    fi
fi
# A separate override is deliberately scoped to the half-hour witness;
# it changes step planning, never the measured 1,800-second gate.
if [[ ${TOXAL_M1_HALF_STEPS+x} ]]; then
    [[ "$mode" == half-hour && "$TOXAL_M1_HALF_STEPS" =~ ^[1-9][0-9]$ ]] ||
        { echo 'Half-hour step override requires half-hour mode and 12–32 steps' >&2; exit 2; }
    steps=$TOXAL_M1_HALF_STEPS
    (( steps >= 12 && steps <= 32 )) ||
        { echo 'Half-hour step override requires 12–32 steps' >&2; exit 2; }
    split=$((steps-2))
    if (( steps > 18 )); then
        space_mib=$((space_mib + ((steps-18)*frame+1048575)/1048576))
    fi
fi
cap=${TOXAL_M1_VA_CAP_MIB:-8000}
[[ "$cap" =~ ^[1-9][0-9]{1,5}$ ]] || { echo 'Invalid virtual limit' >&2; exit 2; }
collect_phases=${TOXAL_M1_PHASE_TIMINGS-0}
[[ "$collect_phases" == 0 || "$collect_phases" == 1 ]] || { echo 'Invalid phase timing option' >&2; exit 2; }
early_release=${TOXAL_M1_EARLY_RELEASE-0}
[[ "$early_release" == 0 || "$early_release" == 1 ]] || { echo 'TOXAL_M1_EARLY_RELEASE must be 0 or 1' >&2; exit 2; }
preflight_only=${TOXAL_M1_PREFLIGHT_ONLY-0}
[[ "$preflight_only" == 0 || "$preflight_only" == 1 ]] ||
    { echo 'Invalid preflight-only option' >&2; exit 2; }
trace_mode=${TOXAL_M1_TRACE-all}
case "$trace_mode" in
    all) ;;
    bounded)
        # v2 writes 3 coordinates, temperature, and 4 base-ten indices
        # per tetrahedron. Bound each coordinate/temperature token plus separator
        # by 25 bytes, each index by the decimal width of the node count plus one.
        # Account for the two raw suffixes, one rejected cap frame and tool margin.
        nodes=$((frame/8))
        checkpoint_bytes=$((100*nodes + 4*(${#nodes}+1)*cells + 4096))
        space_mib=$((32 + ((2*(steps-split+1)*frame+frame+checkpoint_bytes+1048575)/1048576)))
        ;;
    *) echo 'TOXAL_M1_TRACE must be all or bounded' >&2; exit 2 ;;
esac
# Optionally keep compact proof on persistent backing while raw evidence
# and the witness live on fast, possibly nonpersistent scratch.
durable=${TOXAL_M1_DURABLE_DIR-}
if [[ -n "$durable" ]]; then
    [[ "$trace_mode" == bounded ]] ||
        { echo 'A separate durable directory requires bounded evidence' >&2; exit 2; }
    durable=$(realpath -m -- "$durable")
    raw=$(realpath -m -- "$2")
    [[ "$raw/" != "$durable/"* && "$durable/" != "$raw/"* ]] ||
        { echo 'Durable evidence and raw output must be separate trees' >&2; exit 2; }
    [[ ! -e "$raw" && ! -L "$raw" && ! -e "$durable" && ! -L "$durable" ]] ||
        { echo 'Endurance output directories must both be new' >&2; exit 2; }
fi
# Create an exclusive output directory. No rerun can mix old and new evidence.
mkdir -- "$2"
cd -- "$2"
if [[ -n "$durable" ]]; then
    mkdir -- "$durable"
    # Symlink destinations only in the exclusive directories just created.
    # Phase files are append/flush checkpoints, not substitutes for raw data.
    for artifact in status.txt full.progress full.ledger full.memory \
        full.csv full.err full.phases full.cg capture.err resume.csv resume.err \
        resume.ledger cap.csv cap.err cap.ledger corrupt.csv corrupt.err state.sha256; do
        ln -s -- "$durable/$artifact" "$artifact"
    done
    printf 'raw_directory=%s\n' "$PWD" >"$durable/raw-location.txt"
fi
unset TOXAL_STATIC_MATERIALS TOXAL_CAPACITY_MEMORY_CSV TOXAL_CG_ITERATION_CAP TOXAL_ENDURANCE_PROGRESS TOXAL_ENDURANCE_PHASES TOXAL_ENDURANCE_CG_TIMINGS TOXAL_ENDURANCE_MEMORY TOXAL_EARLY_RELEASE_IC0
if [[ "$early_release" == 1 ]]; then export TOXAL_EARLY_RELEASE_IC0=1; fi
run() (ulimit -v "$((cap*1024))" && exec ./solve "$@")
printf 'mode=%s\nprofile=%s\nsteps=%s\ncheckpoint_step=%s\nminimum_solver_seconds=%s\ncap_mib=%s\nphase_timing=%s\nearly_release=%s\ntrace_mode=%s\nrequired_disk_mib=%s\nstarted=%s\n' \
    "$mode" "$profile" "$steps" "$split" "$minimum" "$cap" "$collect_phases" "$early_release" "$trace_mode" "$space_mib" "$(date -u +%FT%TZ)" >status.txt
phase=preflight
finish() {
    local rc=$?
    trap - EXIT
    if [[ $rc != 0 ]]; then
        printf 'failed_phase=%s\nexit_code=%s\nfinished=%s\n' \
            "$phase" "$rc" "$(date -u +%FT%TZ)" >>status.txt
    fi
    exit "$rc"
}
trap finish EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
mark() {
    phase=$1
    printf 'phase=%s,%s\n' "$phase" "$(date -u +%FT%TZ)" >>status.txt
}
mark preflight
python3 - "$space_mib" "$durable" >>status.txt <<'PYCODE'
import os
import shutil
import sys

required = int(sys.argv[1])
durable = sys.argv[2]
mib = 1024 * 1024
# When raw evidence is on a different volume, verify that the durable
# logs and manifests have their own headroom. Reserve the same amount
# on the shared volume if both paths consume the same free space.
durable_reserve = 32
if durable and os.stat(".").st_dev == os.stat(durable).st_dev:
    required += durable_reserve
    print(f"combined_required_disk_mib={required}")
available = shutil.disk_usage(".").free // mib
print(f"available_disk_mib={available}")
if available < required:
    raise SystemExit(f"Only {available} MiB free; need {required} MiB for endurance evidence.")
if durable:
    durable_available = shutil.disk_usage(durable).free // mib
    print(f"required_durable_disk_mib={durable_reserve}")
    print(f"available_durable_disk_mib={durable_available}")
    if durable_available < durable_reserve:
        raise SystemExit(
            f"Only {durable_available} MiB free on the durable evidence volume; "
            f"need {durable_reserve} MiB before launching the solver."
        )
PYCODE
if [[ "$preflight_only" == 1 ]]; then
    mark preflight_only
    printf 'PREFLIGHT_OK_ONLY\nfinished=%s\n' "$(date -u +%FT%TZ)" >>status.txt
    cat status.txt
    exit 0
fi
mark build_witness
"${CXX:-c++}" -O3 -DNDEBUG -std=c++20 -DTOXAL_WITNESS_CHECKPOINT_V2 -DTOXAL_WITNESS_STREAM_STEP_LEDGER -DTOXAL_WITNESS_PHASE_TIMINGS -DTOXAL_WITNESS_EARLY_RELEASE_IC0 -I"$build/include" \
    "$here/verify_main_dynamic_capacity_3d.cpp" "$archive" -o solve
mark uninterrupted_solve
export TOXAL_ENDURANCE_MEMORY=full.memory
if [[ "$collect_phases" == 1 ]]; then
    export TOXAL_ENDURANCE_PHASES=full.phases TOXAL_ENDURANCE_CG_TIMINGS=full.cg
fi
run_full() {
    TOXAL_ENDURANCE_PROGRESS=full.progress run 100000000 moving "$profile" "$1" "$steps" --save-v2 state.chk full.ledger "$split" >full.csv 2>full.err
}
trace=full.trace
trace_args=()
if [[ "$trace_mode" == bounded ]]; then
    trace=full.suffix
    manifest=${durable:+$durable/}full.frames.csv
    trace_args=(--manifest "$manifest" --split "$split")
    exec {capture_fd}> >(exec python3 "$here/thermal_m1_trace_evidence.py" "$manifest" "$trace" "$frame" "$steps" "$split" 2>capture.err)
    capture_pid=$!
    solver_rc=0
    run_full "/dev/fd/$capture_fd" || solver_rc=$?
    exec {capture_fd}>&-
    capture_rc=0
    wait "$capture_pid" || capture_rc=$?
    (( solver_rc == 0 )) || exit "$solver_rc"
    (( capture_rc == 0 )) || exit "$capture_rc"
else
    run_full "$trace"
fi
unset TOXAL_ENDURANCE_PHASES TOXAL_ENDURANCE_CG_TIMINGS TOXAL_ENDURANCE_MEMORY
mark audit_uninterrupted
phase_args=()
if [[ "$collect_phases" == 1 ]]; then phase_args+=(--phases full.phases --cg full.cg); fi
python3 "$here/check_thermal_m1_progress.py" full.progress "$trace" "$frame" --ledger full.ledger --memory full.memory --cap-kib "$((cap*1024))" --steps "$steps" --minimum "$minimum" "${phase_args[@]}" "${trace_args[@]}"
printf 'uninterrupted_finished=%s\n' "$(date -u +%FT%TZ)" >>status.txt
sha256sum state.chk >state.sha256
remaining=$((steps-split))
mark exact_restart
run 100000000 moving "$profile" resume.trace "$remaining" --resume-v2 state.chk resume.ledger >resume.csv 2>resume.err
if [[ "$trace_mode" == bounded ]]; then
    cmp "$trace" resume.trace
else
    tail -c "$(((remaining+1)*frame))" "$trace" | cmp - resume.trace
fi
tail -n "$remaining" full.ledger | cmp - resume.ledger
mark reject_capped_iteration
TOXAL_CG_ITERATION_CAP=1 run 100000000 moving "$profile" cap.trace 1 --resume-v2 state.chk cap.ledger >cap.csv 2>cap.err
grep -q "^${cells},100000000,moving,linear_reject,1," cap.csv
grep -Fx 'Transient 3D step 1 failed: Maximum iteration count reached before convergence.' cap.err
[[ "$(wc -c <cap.trace)" == "$frame" && ! -s cap.ledger ]]
cmp -n "$frame" cap.trace resume.trace
mark reject_corrupt_checkpoint
python3 "$here/check_thermal_m1_corruption.py" "$profile" "$cap"
mark final_audit
sha256sum -c state.sha256
sha256sum "$trace" resume.trace full.ledger resume.ledger
if [[ "$trace_mode" == bounded ]]; then sha256sum "$manifest"; fi
python3 - "$cells" "$steps" "$remaining" "$frame" "$trace" "$trace_mode" <<'PY'
import csv, sys
from pathlib import Path
cells, steps, remaining, frame=map(int,sys.argv[1:5])
trace, trace_mode = sys.argv[5:]
a,b=(next(csv.reader(open(f"{name}.csv"))) for name in ("full","resume"))
assert a[:5]==[str(cells),"100000000","moving","pass",str(steps+1)],a
assert b[:5]==[str(cells),"100000000","moving","pass",str(remaining+1)],b
assert Path(trace).stat().st_size==((remaining if trace_mode == "bounded" else steps)+1)*frame
assert len(Path("full.ledger").read_text().splitlines())==steps
assert float(a[7])<=2e-7 and float(a[10])<=1e-6 and float(a[13])<=1e-6,a
print(f"cells={cells}, steps={steps}, witness_wall_seconds={a[-3]}, peak_rss_kib={a[-2]}, peak_virtual_kib={a[-1]}")
PY
mark complete
if [[ -n "$durable" ]]; then
    retained=("$trace" resume.trace cap.trace state.chk full.ledger resume.ledger)
    if [[ "$trace_mode" == bounded ]]; then
        retained+=("$manifest")
    fi
    sha256sum -- "${retained[@]}" >"$durable/final-artifacts.sha256"
fi
echo "$pass_marker" >>status.txt
cat status.txt
