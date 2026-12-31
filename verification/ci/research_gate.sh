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
# Verify installed, relocated dependency propagation and exact CSR results.
CMAKE_BIN="$cmake_bin" CTEST_BIN="$ctest_bin" bash "$src/verification/experiments/installed_parallel_consumer/verify.sh" "$build" "$out/installed"
(
 cd "$out"
 sha256sum run1/*.csv oracle.csv ctest.log installed/ctest.log installed/repeat.log > SHA256SUMS
)
