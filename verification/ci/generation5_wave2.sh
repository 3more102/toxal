#!/usr/bin/env bash
set -euo pipefail
src=$(realpath "${1:?integrated checkout}")
build=$(realpath "${2:?compiled build}")
out=$(realpath -m "${3:?new output directory}")
test ! -e "$out"
mkdir -p "$out"/bin
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONHASHSEED=41
# Link all four independent benchmark drivers to the identical integrated core.
dirs=(radiative_steady_heat_2d rt1_flux_3d tensor_matrix_free_diffusion_3d reliable_cg_refinement)
for d in "${dirs[@]}";do
  p="$src/verification/experiments/$d"
  driver="$p/driver.cpp"; test -f "$driver" || driver="$p/benchmark.cpp"
  "${CXX:-c++}" -std=c++20 -O2 -pthread -I"$src/include" -I"$src/tests" "$driver" "$build/libtoxal_core.a" -o "$out/bin/$d"
done
for i in 1 2; do
 for d in "${dirs[@]}"; do
  p="$src/verification/experiments/$d"
  dest="$out/run$i/$d"; mkdir -p "$dest"
  "$out/bin/$d" "$dest"
  case "$d" in
    tensor_matrix_free_diffusion_3d|reliable_cg_refinement)
      python "$p/oracle.py" "$dest";;
    *)
      python "$p/oracle.py" "$dest" "$dest/reference"
      if test -f "$p/rational_oracle.py"; then python "$p/rational_oracle.py" "$dest" "$dest/rational";fi;;
  esac
 done
done
for d in "${dirs[@]}";do
  # Cost/timing traces are not deterministic; compare science only.
  while IFS= read -r -d '' f;do
    rel=${f#"$out/run1/"}
    cmp "$f" "$out/run2/$rel"
    (cd "$out";sha256sum "run1/$rel" >> SHA256SUMS)
  done < <(find "$out/run1/$d" -type f -name '*.csv' ! -iname '*cost*' ! -iname '*timing*' -print0 | sort -z)
done
