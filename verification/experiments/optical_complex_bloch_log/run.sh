#!/usr/bin/env bash
set -euo pipefail
src=$(realpath "$1");out=$(realpath -m "$2");mkdir -p "$out"
for o in O1 O2;do
 mkdir -p "$out/$o"
 flags=(-std=c++20 "-$o" -pthread -I"$src/include")
 for f in optics optical_bloch_1d optical_complex_bloch_log optical_oblique_log_sensitivity optical_oblique_layer_absorption_log optical_layer_absorption_log optical_log_sensitivity optical_oblique_log_stack optical_log_stack optical_stack_batch;do
  "${CXX:-c++}" "${flags[@]}" -c "$src/src/physics/$f.cpp" -o "$out/$o/$f.o"
 done
 ar rcs "$out/$o/core.a" "$out/$o/"*.o
 for t in optical_complex_bloch_log optical_bloch_1d optical_bloch_slope_1d optical_oblique_log_sensitivity optical_oblique_layer_absorption_log optical_layer_absorption_log optical_log_sensitivity optical_oblique_log_stack optical_log_stack optics_reference optical_small_index_transfer optics_oblique_critical optical_plasmon_stability optical_stack_batch;do
  "${CXX:-c++}" "${flags[@]}" "$src/tests/test_$t.cpp" "$out/$o/core.a" -o "$out/$o/test_$t"
  "$out/$o/test_$t"
 done
 "${CXX:-c++}" "${flags[@]}" "$src/verification/experiments/optical_complex_bloch_log/driver.cpp" "$out/$o/core.a" -o "$out/$o/driver"
 "$out/$o/driver" "$out/$o/raw"
 python "$src/verification/experiments/optical_complex_bloch_log/oracle.py" "$out/$o/raw"
done
for f in summary.csv layers.csv independent.csv;do cmp "$out/O1/raw/$f" "$out/O2/raw/$f";done
