#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 3 ]]; then
    echo "Usage: $0 BASELINE_CHECKOUT CANDIDATE_CHECKOUT NEW_OUTPUT_DIRECTORY" >&2
    exit 2
fi
baseline=$(realpath -e "$1")
candidate=$(realpath -e "$2")
source_root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mkdir "$3"
cd "$3"

for variant in baseline candidate; do
    "${CXX:-c++}" -O3 -DNDEBUG -std=c++20 -I"$baseline/include" \
        "$source_root/verify_main_static_stream_3d.cpp" \
        "${!variant}/build/libtoxal_core.a" -o "static.$variant"
    "${CXX:-c++}" -O3 -DNDEBUG -std=c++20 -I"$baseline/include" \
        "$source_root/verify_main_mixed_film_scale_3d.cpp" \
        "${!variant}/build/libtoxal_core.a" -o "dynamic.$variant"
done
run_pair() {
    local type=$1 sample=$2
    shift 2
    local -a order=(baseline candidate)
    if [[ $sample == 2 ]]; then order=(candidate baseline); fi
    local variant output
    for variant in "${order[@]}"; do
        output="$type.$variant.$sample"
        "./$type.$variant" "$@" "$output.trace" >"$output.csv" 2>"$output.err"
        tail -1 "$output.csv"
    done
    cmp "$type.baseline.$sample.trace" "$type.candidate.$sample.trace"
    cmp "$type.baseline.1.trace" "$type.candidate.$sample.trace"
}
for sample in 1 2; do run_pair static "$sample" triple static solve; done
for sample in 1 2; do run_pair dynamic "$sample" mixed-triple; done
sha256sum {static,dynamic}.candidate.1.trace

for variant in baseline candidate; do
    output="dynamic.$variant.fault"
    "./dynamic.$variant" mixed-triple "$output.trace" --fault >"$output.csv" 2>"$output.err"
    grep -Fx '1,2,2359296,9437184,Scalar 3D conductivity must be finite and positive.' "$output.csv"
    cmp -n "$(wc -c < "$output.trace")" "$output.trace" dynamic.candidate.1.trace
done
cmp dynamic.baseline.fault.trace dynamic.candidate.fault.trace

# Test a fixed virtual-memory envelope in independent processes.
for type in static dynamic; do
    if [[ $type == static ]]; then
        args=(triple static solve)
        cap_mib=${TOXAL_STATIC_CAP_MIB:-2100}
    else
        args=(mixed-triple)
        cap_mib=${TOXAL_DYNAMIC_CAP_MIB:-2100}
    fi
    [[ $cap_mib =~ ^(0|[1-9][0-9]{0,5})$ ]] || exit 2
    if [[ $cap_mib == 0 ]]; then continue; fi
    (ulimit -v "$((cap_mib*1024))"; "./$type.candidate" "${args[@]}" "$type.candidate.cap.trace") \
        >"$type.candidate.cap.csv" 2>"$type.candidate.cap.err"
    cmp "$type.candidate.1.trace" "$type.candidate.cap.trace"
    rc=0
    (ulimit -v "$((cap_mib*1024))"; "./$type.baseline" "${args[@]}" "$type.baseline.cap.trace") \
        >"$type.baseline.cap.csv" 2>"$type.baseline.cap.err" || rc=$?
    [[ $rc == 1 ]]
    grep -Fx std::bad_alloc "$type.baseline.cap.err"
    if [[ -s "$type.baseline.cap.trace" ]]; then
        cmp -n "$(wc -c < "$type.baseline.cap.trace")" "$type.baseline.cap.trace" "$type.baseline.1.trace"
    fi
    echo "$cap_mib" >"$type.cap_mib"
done
