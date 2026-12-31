#!/usr/bin/env bash
set -euo pipefail
src=$(realpath "${1:?source checkout}")
build=$(realpath "${2:?completed Release build}")
out=$(realpath -m "${3:?new independent output folder}")
cmake_bin=${CMAKE_BIN:-cmake}
ctest_bin=${CTEST_BIN:-ctest}
test ! -e "$out"
mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
{
 "$cmake_bin" --version
 python --version
 python -c 'import numpy,scipy; print("numpy",numpy.__version__,"scipy",scipy.__version__)'
} > "$out/versions.txt"
# The build is configured by the calling workflow. Run all registered tests.
"$ctest_bin" --test-dir "$build" -C Release --output-on-failure -j 3 | tee "$out/ctest.log"
# Require the exact three science datasets to repeat on this host, then check
# the independent analytical/sparse reference. Do not require cross-host bits.
case_dir="$src/verification/experiments/integrated_cartesian_thermoelastic"
for i in 1 2; do python "$case_dir/timed_run.py" "$build/toxal_integrated_cartesian_thermoelastic" "$out/run$i" 2>"$out/timing$i.txt";done
for item in cross.csv cross-nodes.csv cross-cells.csv;do cmp "$out/run1/$item" "$out/run2/$item";done
python "$case_dir/cross_oracle.py" "$out/run1" >"$out/oracle.csv" 2>"$out/oracle.log"
# Independently reproduce actual coupled and optimized passive fixtures (G3T09/T16).
for i in 1 2; do
  python "$src/verification/experiments/optical_electrothermal_3d/timed_run.py" \
    "$build/toxal_optical_electrothermal_3d_benchmark" "$out/optical-electrothermal$i" 2>"$out/optical-electrothermal$i.time.txt"
  "$build/toxal_scalar_cavity_layout_2d_benchmark" "$out/scalar-cavity$i"
  python "$src/verification/experiments/scalar_cavity_layout_2d/oracle.py" "$out/scalar-cavity$i" >"$out/scalar-cavity$i.oracle.log"
done
for item in summary.csv nodes.csv cells.csv source.csv optical.csv history.csv terminals.csv coupled_coupon.vtk; do
  cmp "$out/optical-electrothermal1/$item" "$out/optical-electrothermal2/$item"
done
for item in cells.csv designs.csv exhaustive.csv fd.csv fd_oracle.csv gradient.csv holdout.csv nodes.csv oracle.csv summary.csv trial_oracle.csv trials.csv; do
  cmp "$out/scalar-cavity1/$item" "$out/scalar-cavity2/$item"
done
python "$src/verification/experiments/optical_electrothermal_3d/oracle.py" "$out/optical-electrothermal1" "$out/optical-electrothermal-reference" >"$out/optical-electrothermal.oracle.log"
# Verify installed, relocated dependency propagation and exact CSR results.
CMAKE_BIN="$cmake_bin" CTEST_BIN="$ctest_bin" bash "$src/verification/experiments/installed_parallel_consumer/verify.sh" "$build" "$out/installed"
(
 cd "$out"
 sha256sum run1/*.csv oracle.csv ctest.log installed/ctest.log installed/repeat.log optical-electrothermal1/*.csv optical-electrothermal1/*.vtk optical-electrothermal-reference/*.csv scalar-cavity1/*.csv > SHA256SUMS
)
