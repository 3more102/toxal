#!/usr/bin/env bash
# Replay a complete verified 30M scale trace; never repeat the full solve.
set -euo pipefail
[[ $# == 1 ]] || { echo "Usage: $0 VERIFIED_SCALE_RUN_DIRECTORY" >&2; exit 2; }
cd -- "$1"
for line in SCALE_PROBE_MULTI_STEP_PASS cells=30081024 steps=4 capacity=dynamic early_release=1 recovery=1; do
    grep -Fxq "$line" status.txt
done
cap=$(sed -n 's/^cap_mib=//p' status.txt)
[[ "$cap" =~ ^[1-9][0-9]{1,5}$ ]]
cap_kib=$((1024*cap))
frame=$((129*129*307*8))
test "$(stat -c %s scale.trace)" = "$((5*frame))"
test "$(wc -l <scale.ledger)" = 4
grep -q '^30081024,100000000,moving,pass,5,' scale.csv
[[ ! -e recovery.status && ! -e resume.trace && ! -e cap.trace && ! -e corrupt.trace ]]
# zstd does not follow symlinks by default. The collector already verified
# the regular file and can expose it via a link for a separate disk store.
compressed=$(realpath -e state.chk.zst)
test -f "$compressed"
unset TOXAL_STATIC_MATERIALS TOXAL_CAPACITY_MEMORY_CSV TOXAL_CG_ITERATION_CAP \
    TOXAL_ENDURANCE_PROGRESS TOXAL_ENDURANCE_PHASES TOXAL_ENDURANCE_CG_TIMINGS TOXAL_ENDURANCE_MEMORY
export TOXAL_EARLY_RELEASE_IC0=1
printf 'started=%s\n' "$(date -u +%FT%TZ)" >recovery.status
phase=preflight
finish() {
    local rc=$?
    trap - EXIT
    if (( rc != 0 )); then
        printf 'failed_phase=%s\n' "$phase" >>recovery.status
    fi
    printf 'exit_code=%s\nfinished=%s\n' "$rc" "$(date -u +%FT%TZ)" >>recovery.status
    exit "$rc"
}
trap finish EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
run_recovery() (ulimit -v "$cap_kib" && exec ./solve 100000000 moving scale30 "$@")
phase=exact_restart
sha256sum state.chk.zst >state.sha256
zstd -dc -- "$compressed" | sha256sum >native-state.sha256
zstd -dc -- "$compressed" | run_recovery resume.trace 1 --resume-v2 /dev/stdin resume.ledger >resume.csv 2>resume.err
grep -q '^30081024,100000000,moving,pass,2,' resume.csv
tail -c "$((2*frame))" scale.trace | cmp - resume.trace
tail -n 1 scale.ledger | cmp - resume.ledger
phase=reject_capped_iteration
zstd -dc -- "$compressed" | TOXAL_CG_ITERATION_CAP=1 run_recovery cap.trace 1 --resume-v2 /dev/stdin cap.ledger >cap.csv 2>cap.err
grep -q '^30081024,100000000,moving,linear_reject,1,' cap.csv
grep -Fx 'Transient 3D step 1 failed: Maximum iteration count reached before convergence.' cap.err
[[ "$(wc -c <cap.trace)" == "$frame" && ! -s cap.ledger ]]
cmp -n "$frame" cap.trace resume.trace
phase=reject_corrupt_checkpoint
rc=0
# Alter one ASCII digit of the valid finite time, leaving the stored CRC
# and all mesh and temperature bytes intact. No large temporary decode.
zstd -dc -- "$compressed" | python3 -c '
import shutil,sys
src,dst=sys.stdin.buffer,sys.stdout.buffer
header=src.readline(128)
time=src.readline(128)
assert header==b"TOXAL_THERMAL_CHECKPOINT_3D 2\n" and time.startswith(b"time ") and time.endswith(b"\n")
i=next(i for i,c in enumerate(time) if 48<=c<=57)
dst.write(header+time[:i]+(b"8" if time[i]==57 else b"9")+time[i+1:])
shutil.copyfileobj(src,dst,1024*1024)
' | run_recovery corrupt.trace 1 --resume-v2 /dev/stdin corrupt.ledger >corrupt.csv 2>corrupt.err || rc=$?
[[ "$rc" == 1 && ! -s corrupt.trace && ! -e corrupt.ledger ]]
grep -Fx '3D thermal checkpoint CRC-64 mismatch.' corrupt.err
phase=audit_recovery
sha256sum -c state.sha256
sha256sum scale.trace resume.trace cap.trace scale.ledger resume.ledger state.chk.zst >recovery-artifacts.sha256
echo 'SCALE_PROBE_V2_RECOVERY_PASS' >>recovery.status
