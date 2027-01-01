#!/usr/bin/env bash
set -euo pipefail
src=$(realpath "${1:?combined source}");lib=$(realpath "${2:?core archive}");out=$(realpath -m "${3:?output}");replays=${4:-2};opt=${5:-O2}
test ! -e "$out";mkdir -p "$out/bin"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONHASHSEED=41
flags=(-std=c++20 "-$opt" -pthread -I"$src/include" -I"$src/tests" -I"$src/src/linalg")
tests=(passive_graph_kron passive_graph_box passive_graph_nonlinear passive_graph_nonlinear_box passive_graph_nonlinear_tightening passive_graph_nonlinear_schedule fvm_conservative_transfer_3d fvm_capacity_weighted_transfer_3d generation6_wave3_interactions)
tf=()
for t in "${tests[@]}";do tf+=("$src/tests/test_$t.cpp");done
"${CXX:-c++}" "${flags[@]}" "$src/tests/test_main.cpp" "${tf[@]}" "$lib" -o "$out/bin/focused"
"$out/bin/focused" |tee "$out/focused.log"
for t in optical_oblique_log_stack optical_log_sensitivity optical_layer_absorption_log optical_log_stack optics_reference optical_small_index_transfer optics_oblique_critical optical_plasmon_stability optical_stack_batch;do
 "${CXX:-c++}" "${flags[@]}" "$src/tests/test_$t.cpp" "$lib" -o "$out/bin/test_$t"
 "$out/bin/test_$t" |tee "$out/$t.log"
done
dirs=(optical_oblique_log_stack optical_log_sensitivity passive_graph_nonlinear_tightening capacity_weighted_transfer_3d optical_layer_absorption_log passive_graph_nonlinear_schedule)
for d in "${dirs[@]}";do
 p="$src/verification/experiments/$d"
 "${CXX:-c++}" "${flags[@]}" "$p/driver.cpp" "$lib" -o "$out/bin/$d"
done
for ((i=1;i<=replays;i++));do
 for d in "${dirs[@]}";do
  p="$src/verification/experiments/$d";dest="$out/run$i/$d";mkdir -p "$dest"
  case "$d" in
   passive_graph_nonlinear_tightening|passive_graph_nonlinear_schedule) "$out/bin/$d" >"$dest/results.csv";python "$p/oracle.py" "$dest/results.csv";;
   *) "$out/bin/$d" "$dest";python "$p/oracle.py" "$dest";;
  esac
 done
done
for d in "${dirs[@]}";do
 while IFS= read -r -d '' f;do
  rel=${f#"$out/run1/"}
  for ((i=2;i<=replays;i++));do cmp "$f" "$out/run$i/$rel";done
  (cd "$out/run1";sha256sum "$rel")>>"$out/SHA256SUMS"
 done < <(find "$out/run1/$d" -type f -name '*.csv' ! -iname '*timing*' ! -iname '*cost*' -print0|sort -z)
done
(cd "$out/run1";sha256sum -c ../SHA256SUMS)
