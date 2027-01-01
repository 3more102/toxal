#!/usr/bin/env bash
# Run all wave-four tests and independent numerical oracles against one CMake-built core.
set -euo pipefail
src=$(realpath "${1:?integrated checkout}")
build=$(realpath "${2:?CMake build directory}")
out=$(realpath -m "${3:?new evidence directory}")
test ! -e "$out"; mkdir -p "$out/bin"
test -f "$build/libtoxal_core.a"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONHASHSEED=41
dirs=(compatible_graph_laplacian passive_graph_uniformization event_aligned_heat driven_graph_uniformization)
tests=(test_main test_conjugate_gradient test_csr_matrix test_compatible_graph_laplacian test_passive_graph_uniformization test_driven_graph_uniformization test_fvm_transient_heat_3d)
paths=()
for t in "${tests[@]}"; do paths+=("$src/tests/$t.cpp"); done
"${CXX:-c++}" -std=c++20 -O2 -pthread -I"$src/include" -I"$src/tests" "${paths[@]}" "$build/libtoxal_core.a" -o "$out/bin/focused"
"$out/bin/focused" | tee "$out/focused.log"
for d in "${dirs[@]}"; do
 expdir="$src/verification/experiments/$d"; driver="$expdir/driver.cpp";test -f "$driver"||driver="$expdir/benchmark.cpp"
 "${CXX:-c++}" -std=c++20 -O2 -pthread -I"$src/include" "$driver" "$build/libtoxal_core.a" -o "$out/bin/$d"
done
for n in 1 2; do
 for d in "${dirs[@]}"; do
  expdir="$src/verification/experiments/$d"
  dest="$out/run$n/$d.raw"; mkdir -p "$dest"
  case "$d" in
    compatible_graph_laplacian|event_aligned_heat) "$out/bin/$d" "$dest"; python "$expdir/oracle.py" "$dest" ;;
    *) "$out/bin/$d" > "$dest/results.csv"; python "$expdir/oracle.py" "$dest/results.csv" ;;
  esac
 done
done
bash "$src/verification/ci/generation5_wave4_compare.sh" "$out/run1" "$out/run2" | tee "$out/SHA256SUMS"
cd "$out/run1"; sha256sum -c ../SHA256SUMS
