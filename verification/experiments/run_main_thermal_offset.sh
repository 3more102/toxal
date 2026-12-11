#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 2 ]]; then
    echo "Usage: $0 BUILT_CHECKOUT NEW_OUTPUT_DIRECTORY" >&2
    exit 2
fi
checkout=$(realpath -e "$1")
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mkdir "$2"
cd "$2"
"${CXX:-c++}" -Wall -Wextra -Wpedantic -O3 -DNDEBUG -std=c++20 -I"$checkout/include" \
    "$here/verify_main_thermal_offset_3d.cpp" "$checkout/build/libtoxal_core.a" -o offset
header='cells,K_ratio,mode,tight,checked,outcome,callbacks,total_iterations,max_cg_gate_fraction,max_field_K,max_storage_J,max_weak_reaction_J,max_wall_flux_J,max_exact_rounded_wall_flux_J,max_weak_vs_wall_J,max_balance_J,max_source_J,max_robin_J,rejected_step,rejected_time_s,rejected_residual_J'
echo "$header" > offset-wide.csv
echo "$header" > offset-mega.csv
for ratio in 10000 1000000 100000000 10000000000; do
    for mode in absolute constant moving; do ./offset "$ratio" "$mode"; done
done >> offset-wide.csv 2> offset-wide.err
for mode in absolute moving; do ./offset 1000000 "$mode" tight; done >> offset-wide.csv 2>> offset-wide.err
for mode in absolute moving; do ./offset 1000000 "$mode" standard wide checked; done >> offset-wide.csv 2>> offset-wide.err
for mode in absolute moving; do
    ./offset 10000000000 "$mode" standard mega
    ./offset 10000000000 "$mode" standard mega checked
done >> offset-mega.csv 2> offset-mega.err
python3 "$here/check_main_thermal_offset.py" offset-wide.csv offset-mega.csv
