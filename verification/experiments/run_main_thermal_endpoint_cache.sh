#!/usr/bin/env bash
set -euo pipefail
source_root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
"$source_root/run_main_thermal_projection.sh" "$@"
cd "$3"

for material in static-k static-c; do
    for variant in baseline candidate; do
        output="one-varying.$material.$variant"
        "./static.$variant" small "$material" solve "$output.trace" >"$output.csv" 2>"$output.err"
    done
    cmp "one-varying.$material.baseline.trace" "one-varying.$material.candidate.trace"
done
