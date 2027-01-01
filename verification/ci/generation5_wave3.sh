#!/usr/bin/env bash
set -euo pipefail
src=$(realpath "${1:?integrated checkout}")
build=$(realpath "${2:?compiled build}")
out=$(realpath -m "${3:?new output directory}")
test ! -e "$out"; mkdir -p "$out"/bin
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONHASHSEED=41
dirs=(fvm_sdirk2_3d radiative_continuation_2d csr_condition_bounds temporal_residual_audit thermal_conductivity_box_3d)
for d in "${dirs[@]}";do
 p="$src/verification/experiments/$d"; driver="$p/driver.cpp";test -f "$driver"||driver="$p/benchmark.cpp"
 "${CXX:-c++}" -std=c++20 -O2 -pthread -I"$src/include" -I"$src/tests" "$driver" "$build/libtoxal_core.a" -o "$out/bin/$d"
done
# All feature test registrations exist in the aggregate target; these focused
# runs exercise each explicitly while sharing precisely the same linked core.
"${CXX:-c++}" -std=c++20 -O2 -pthread -I"$src/include" -I"$src/tests" "$src/tests/test_main.cpp" "$src/tests/test_csr_condition_bounds.cpp" "$src/tests/test_thermal_conductivity_box_3d.cpp" "$build/libtoxal_core.a" -o "$out/bin/condition_and_box_tests"
"$out/bin/condition_and_box_tests" | tee "$out/condition_and_box_tests.log"
for i in 1 2;do
 for d in "${dirs[@]}";do
  p="$src/verification/experiments/$d";dest="$out/run$i/$d";mkdir -p "$dest"
  if test "$d" = thermal_conductivity_box_3d; then
   "$out/bin/$d" >"$dest/leaves.csv"
   python "$p/oracle.py" "$dest/leaves.csv"
  else
   "$out/bin/$d" "$dest"
   case "$d" in
     fvm_sdirk2_3d|radiative_continuation_2d) python "$p/oracle.py" "$dest" "$dest/reference";;
     *) python "$p/oracle.py" "$dest";;
   esac
  fi
 done
done
for d in "${dirs[@]}";do
 while IFS= read -r -d '' f;do
  rel=${f#"$out/run1/"}
  cmp "$f" "$out/run2/$rel"
  (cd "$out";sha256sum "run1/$rel" >> SHA256SUMS)
 done < <(find "$out/run1/$d" -type f -name '*.csv' ! -iname '*cost*' ! -iname '*timing*' -print0 | sort -z)
done
