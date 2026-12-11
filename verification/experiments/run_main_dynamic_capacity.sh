#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 3 ]]; then
    echo "Usage: $0 PREVIOUS_CHECKOUT CANDIDATE_CHECKOUT NEW_OUTPUT_DIRECTORY" >&2
    exit 2
fi
previous=$(realpath -e "$1")
candidate=$(realpath -e "$2")
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mkdir "$3"
cd "$3"
for version in previous candidate; do
    checkout=${!version}
    "${CXX:-c++}" -Wall -Wextra -Wpedantic -O3 -DNDEBUG -std=c++20 \
        -I"$checkout/include" "$here/verify_main_dynamic_capacity_3d.cpp" \
        "$checkout/build/libtoxal_core.a" -o "$version"
done
header='version,cells,K_ratio,mode,outcome,callbacks,total_iterations,max_cg_gate_fraction,max_field_K,max_storage_J,max_weak_reaction_J,max_wall_flux_J,max_exact_rounded_wall_flux_J,max_weak_vs_wall_J,max_balance_J,max_source_J,max_robin_J,rejected_step,rejected_time_s,rejected_residual_J,solver_s,peak_RSS_KiB,peak_virtual_KiB'
echo "$header" > proof.csv
run() {
    local version=$1 variant=$2
    shift 2
    "./$version" "$@" "$version.$variant.trace" > "$version.$variant.csv"
    sed "s/^/$version,/" "$version.$variant.csv" >> proof.csv
}
for version in previous candidate; do
    run "$version" wrong 10000 wrong wide
    run "$version" absolute 100000000 absolute wide
    run "$version" wide 100000000 moving wide
    run "$version" huge 100000000 moving huge
done
for variant in wrong absolute wide huge; do
    cmp "previous.$variant.trace" "candidate.$variant.trace"
    sha256sum "candidate.$variant.trace"
done
python3 "$here/check_main_dynamic_capacity.py" proof.csv
