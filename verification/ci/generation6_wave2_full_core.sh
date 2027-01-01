#!/usr/bin/env bash
# Compile integrated tests and all six independent drivers against one archive.
# For final integrated qualification pass build/libtoxal_core.a and use two replays.
set -euo pipefail
src=$(realpath "${1:?combined source}");lib=$(realpath "${2:?built core archive}");out=$(realpath -m "${3:?output}");replays=${4:-2};opt=${5:-O2}
test ! -e "$out";mkdir -p "$out/bin"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONHASHSEED=41
flags=(-std=c++20 "-$opt" -pthread -I"$src/include" -I"$src/tests" -I"$src/src/linalg")
tests=(passive_graph_kron passive_graph_box passive_graph_identification passive_graph_interval_identification passive_graph_nonlinear passive_graph_nonlinear_box csr_schur_certificate csr_block_response csr_goal_certificate reliable_cg_refinement conjugate_gradient csr_matrix generation6_wave2_interactions)
tf=()
for t in "${tests[@]}";do tf+=("$src/tests/test_$t.cpp");done
"${CXX:-c++}" "${flags[@]}" "$src/tests/test_main.cpp" "${tf[@]}" "$lib" -o "$out/bin/focused"
"$out/bin/focused" | tee "$out/focused.log"
for t in optical_log_stack optics_reference optical_small_index_transfer optics_oblique_critical optical_plasmon_stability optical_stack_batch;do
 "${CXX:-c++}" "${flags[@]}" "$src/tests/test_$t.cpp" "$lib" -o "$out/bin/test_$t"
 "$out/bin/test_$t" | tee "$out/$t.log"
done
dirs=(passive_graph_identification passive_graph_interval_identification csr_schur_certificate passive_graph_nonlinear optical_log_stack passive_graph_nonlinear_box)
for d in "${dirs[@]}";do
 p="$src/verification/experiments/$d"
 "${CXX:-c++}" "${flags[@]}" "$p/driver.cpp" "$lib" -o "$out/bin/$d"
done
for ((i=1;i<=replays;i++));do
 for d in "${dirs[@]}";do
  p="$src/verification/experiments/$d";dest="$out/run$i/$d"
  mkdir -p "$dest"
  case "$d" in
   csr_schur_certificate|optical_log_stack) "$out/bin/$d" "$dest";python "$p/oracle.py" "$dest";;
   *) "$out/bin/$d" >"$dest/results.csv";python "$p/oracle.py" "$dest/results.csv";;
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
