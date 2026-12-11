#!/usr/bin/env bash
# Linux-only bounded driver for one private, sequential scale experiment.
set -euo pipefail
export LC_ALL=C

if [[ $# -lt 3 || $# -gt 4 || ! $2 =~ ^[0-9]+$ || ${4:-} != "" && ${4:-} != both ]]; then
    echo "usage: $0 /path/to/toxal_adaptive_space_time_tensor CPU FRESH_OUTPUT_DIRECTORY [both]" >&2
    exit 2
fi
probe="$(realpath "$1")"
cpu=$2
out=$3
selection=${4:-full-only}
test -x "$probe"
taskset -c "$cpu" true
mkdir -- "$out"
cd -- "$out"

limit_kib=1048576
# A fresh child inherits the same address-space ceiling on every run.
run() (
    local grid="$1" policy="$2" repeat="$3"
    local name="$grid-$policy-$repeat"
    ulimit -v "$limit_kib"
    timeout --signal=TERM --kill-after=10s 240s \
        taskset -c "$cpu" "$probe" "$grid" full adaptive-profile ic0 "$policy" \
        > "$name.out" 2> "$name.err"
    printf '%s,%s\n' "$name" "$(tail -n 1 "$name.err")"
)

metadata() {
    local peak
    peak="$(awk -F, '$1=="vmpeak-kib" {print $2}' "$1")"
    [[ $peak =~ ^[0-9]+$ ]] && (( peak > 0 && peak <= limit_kib ))
    printf '%s\n' "$peak"
}

# Scale only the opt-in dual-release route. Use a same-process-limit
# anchor at 64; run the larger case twice only if the memory screen passes.
if [[ $selection == both ]]; then
    run 64 release-both 1
    peak="$(metadata 64-release-both-1.err)"
    projected=$(( (peak * 383688 + 270399) / 270400 + 32768 ))
    printf 'projection,release-both,%d,%d\n' "$projected" "$limit_kib"
    if (( projected > limit_kib )); then
        printf 'not_run,72,release-both,projection_exceeds_limit\n'
        exit 0
    fi
    run 72 release-both 1
    metadata 72-release-both-1.err >/dev/null
    run 72 release-both 2
    metadata 72-release-both-2.err >/dev/null
    cmp 72-release-both-1.out 72-release-both-2.out
    cmp <(head -n 5 72-release-both-1.err) <(head -n 5 72-release-both-2.err)
    exit 0
fi

# Validate a known size on this host before moving up. Alternate the two
# policies on the middle grid; the matched control has the same 1 GiB cap.
run 48 release 1
metadata 48-release-1.err >/dev/null
run 56 release 1
metadata 56-release-1.err >/dev/null
run 56 keep 1
metadata 56-keep-1.err >/dev/null
run 56 keep 2
metadata 56-keep-2.err >/dev/null
run 56 release 2
metadata 56-release-2.err >/dev/null
for run_id in 56-release-2 56-keep-1 56-keep-2; do
    cmp 56-release-1.out "$run_id.out"
    cmp <(head -n 5 56-release-1.err) <(head -n 5 "$run_id.err")
done

# Project from the higher measured VmPeak of the 56 grid using active
# DOF ratios, rounded up, with an additional 32 MiB safety allowance.
# This is a launch screen, not an analytical upper bound; RLIMIT_AS still
# protects the process if the projection underestimates real demand.
for policy in release keep; do
    peak1="$(metadata "56-$policy-1.err")"
    peak2="$(metadata "56-$policy-2.err")"
    peak=$(( peak1 > peak2 ? peak1 : peak2 ))
    projected=$(( (peak * 270400 + 181943) / 181944 + 32768 ))
    printf 'projection,%s,%d,%d\n' "$policy" "$projected" "$limit_kib"
    if (( projected <= limit_kib )); then
        run 64 "$policy" 1
        run 64 "$policy" 2
        cmp "64-$policy-1.out" "64-$policy-2.out"
        cmp <(head -n 5 "64-$policy-1.err") <(head -n 5 "64-$policy-2.err")
    else
        printf 'not_run,64,%s,projection_exceeds_limit\n' "$policy"
    fi
done
if [[ -s 64-release-1.out && -s 64-keep-1.out ]]; then
    cmp 64-release-1.out 64-keep-1.out
    cmp <(head -n 5 64-release-1.err) <(head -n 5 64-keep-1.err)
fi
