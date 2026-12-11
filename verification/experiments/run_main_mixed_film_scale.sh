#!/usr/bin/env bash
# Linux release witness: execute isolated processes sequentially for RSS.
set -euo pipefail
if [[ $# != 3 ]]; then
    echo "Usage: $0 CONTROL_EXE STREAMED_EXE NEW_OUTPUT_DIR" >&2
    exit 2
fi
control=$(realpath -e "$1")
streamed=$(realpath -e "$2")
mkdir "$3"
cd "$3"
cap_kib=2662400 # 2600 MiB; address space, not resident memory
for profile in mixed-base mixed-double mixed-triple; do
    for pair in 1 2; do
        # Reverse execution order in the second pair.
        if [[ $pair == 1 ]]; then order=(control streamed); else order=(streamed control); fi
        for variant in "${order[@]}"; do
            path="$profile.$variant.$pair"
            "${!variant}" "$profile" "$path.trace" > "$path.csv" 2> "$path.err"
        done
        cmp "$profile.control.1.trace" "$profile.control.$pair.trace"
        cmp "$profile.control.1.trace" "$profile.streamed.$pair.trace"
    done
    sha256sum "$profile.streamed.1.trace"
done
for variant in control streamed; do
    path="mixed-triple.$variant.fault"
    "${!variant}" mixed-triple "$path.trace" --fault > "$path.csv" 2> "$path.err"
    grep -Fx '1,2,2359296,9437184,Scalar 3D conductivity must be finite and positive.' "$path.csv"
    cmp -n "$(wc -c < "$path.trace")" "$path.trace" mixed-triple.streamed.1.trace
done
cmp mixed-triple.control.fault.trace mixed-triple.streamed.fault.trace

(ulimit -v "$cap_kib"; "$streamed" mixed-triple mixed-triple.streamed.cap.trace) \
    > mixed-triple.streamed.cap.csv 2> mixed-triple.streamed.cap.err
cmp mixed-triple.streamed.1.trace mixed-triple.streamed.cap.trace
rc=0
(ulimit -v "$cap_kib"; "$control" mixed-triple mixed-triple.control.cap.trace) \
    > mixed-triple.control.cap.csv 2> mixed-triple.control.cap.err || rc=$?
[[ $rc == 1 ]]
grep -Fx 'std::bad_alloc' mixed-triple.control.cap.err

# The useful cap is not a guarantee below the measured virtual-space profile.
rc=0
(ulimit -v 2355200; "$streamed" mixed-triple mixed-triple.streamed.cap2300.trace) \
    > mixed-triple.streamed.cap2300.csv 2> mixed-triple.streamed.cap2300.err || rc=$?
[[ $rc == 1 ]]
grep -Fx 'std::bad_alloc' mixed-triple.streamed.cap2300.err
cmp mixed-triple.streamed.fault.trace mixed-triple.streamed.cap2300.trace
