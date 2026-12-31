#!/usr/bin/env bash
set -euo pipefail
src=$(realpath "${1:?integrated checkout}")
build=$(realpath "${2:?compiled build}")
out=$(realpath -m "${3:?new output directory}")
test ! -e "$out"
mkdir -p "$out"/bin
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONHASHSEED=41
# Link all seven independent benchmark drivers to the identical integrated core.
dirs=(scalar_cavity_spectral_order_2d scalar_cavity_sensitivity_2d electrothermal_functional_certificate_3d coupled_scalar_diffusion_1d nested_thermal_reduced_basis_3d passive_dispersion_fit optical_lorentz_local_exact_1d)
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
    scalar_cavity_spectral_order_2d|coupled_scalar_diffusion_1d|optical_lorentz_local_exact_1d)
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
