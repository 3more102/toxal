#!/bin/bash
set -euo pipefail
root=$(cd "$(dirname "$0")/../../.." && pwd)
out=$(realpath -m "$1");opt=${2:-O2}
[[ "$opt" == O1 || "$opt" == O2 ]] || exit 2
[[ ! -e "$out" ]] || { echo 'new output directory required';exit 2; }
mkdir -p "$out/raw"
cd "$root"
flags=(-std=c++20 "-$opt" -ffp-contract=off -Wall -Wextra -Wpedantic -Wconversion -Wshadow -Iinclude)
sources=(src/physics/anisotropic_laminate_static.cpp src/physics/anisotropic_laminate_energy_sensitivity.cpp)
objs=()
for f in "${sources[@]}";do obj="$out/$(basename "$f" .cpp).o";c++ "${flags[@]}" -c "$f" -o "$obj";objs+=("$obj");done
for t in anisotropic_laminate_static anisotropic_laminate_energy_sensitivity;do
 c++ "${flags[@]}" "tests/test_$t.cpp" "${objs[@]}" -o "$out/$t-tests"
 "$out/$t-tests"
done
c++ "${flags[@]}" verification/experiments/anisotropic_laminate_energy_sensitivity/driver.cpp "${objs[@]}" -o "$out/driver"
"$out/driver" "$out/raw"
python verification/experiments/anisotropic_laminate_energy_sensitivity/oracle.py "$out/raw"
