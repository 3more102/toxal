#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 3 ]]; then
    echo "Usage: $0 CONTROL_EXE CANDIDATE_EXE NEW_OUTPUT_DIRECTORY" >&2
    exit 2
fi
control=$(realpath -e "$1")
candidate=$(realpath -e "$2")
mkdir "$3"
cd "$3"

run_pair() {
    local size=$1 mode=$2 phase=$3 sample=$4 variant path
    local -a order=(control candidate)
    if [[ $sample == 2 ]]; then order=(candidate control); fi
    for variant in "${order[@]}"; do
        path="$size.$mode.$phase.$variant.$sample"
        "${!variant}" "$size" "$mode" "$phase" "$path.trace" >"$path.csv" 2>"$path.err"
        tail -1 "$path.csv"
    done
    cmp "$size.$mode.$phase.control.$sample.trace" "$size.$mode.$phase.candidate.$sample.trace"
    cmp "$size.$mode.$phase.control.1.trace" "$size.$mode.$phase.candidate.$sample.trace"
    sha256sum "$size.$mode.$phase.candidate.$sample.trace"
}

for mode in static static-k static-c; do
    for phase in prepare solve; do run_pair base "$mode" "$phase" 1; done
done
for phase in prepare solve; do
    for sample in 1 2; do run_pair triple static "$phase" "$sample"; done
done
run_pair triple static fault 1
[[ ! -s triple.static.fault.candidate.1.trace ]]

# This tests the preparation phase, not the full transient solve's budget.
cap_kib=1228800
(ulimit -v "$cap_kib"; "$candidate" triple static prepare triple.static.prepare.candidate.cap.trace) \
    >triple.static.prepare.candidate.cap.csv 2>triple.static.prepare.candidate.cap.err
cmp triple.static.prepare.candidate.1.trace triple.static.prepare.candidate.cap.trace
rc=0
(ulimit -v "$cap_kib"; "$control" triple static prepare triple.static.prepare.control.cap.trace) \
    >triple.static.prepare.control.cap.csv 2>triple.static.prepare.control.cap.err || rc=$?
[[ $rc == 1 && ! -s triple.static.prepare.control.cap.trace ]]
grep -Fx 'std::bad_alloc' triple.static.prepare.control.cap.err
