#!/bin/bash
set -euo pipefail
src=$(realpath "$1");lib=$(realpath "$2");out=$(realpath -m "$3")
[[ ! -e "$out" ]] || { echo "new output directory required";exit 2; }
mkdir -p "$out/drivers";export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
names=(stationary_robin_quadrature_3d certified_affine_envelope optical_uniaxial_log_stack passive_graph_harmonic_band optical_graded_stack passive_graph_harmonic_goal quadratic_defect_3d optical_diffuse_angular_transport certified_nonlinear_time_residual p1_exact_flux_3d optical_conductive_sheet_stack exact_dorfler_3d passive_graph_source_response optical_circular_polarization_log refined_p1_dual_transfer optical_rotated_birefringent_log passive_graph_energy_gap transient_cell_affine_capacity_3d optical_spectral_band anisotropic_laminate_static)
for i in $(seq 1 20);do
 t=$(printf '%02d' "$i");n=${names[$((i-1))]}
 if [[ "$i" == 1 ]];then d="$src/verification/$n";else d="$src/verification/experiments/$n";fi
 echo "compile $t $n"
 c++ -std=c++20 -O2 -ffp-contract=off -I"$src/include" -I"$src/src/fem" -I"$src/src/linalg" "$d/driver.cpp" "$lib" -pthread -o "$out/drivers/t$t"
 case "$i" in 10) extra=baseline;;12|15)extra=controls;;*)extra=;;esac
 if [[ -n "$extra" ]];then c++ -std=c++20 -O2 -ffp-contract=off -I"$src/include" -I"$src/src/fem" -I"$src/src/linalg" "$d/$extra.cpp" "$lib" -pthread -o "$out/drivers/t${t}_controls";fi
 for r in 1 2;do
  o="$out/replay-$r/t$t";mkdir -p "$o"
  case "$i" in
   1) "$out/drivers/t$t" "$o/nodes.csv" "$o/cells.csv" "$o/faces.csv" > "$o/summary.csv";python "$d/verify.py" "$o";;
   4|6) "$out/drivers/t$t" > "$o/results.csv";python "$d/verify.py" "$o/results.csv";;
   7) "$out/drivers/t$t" > "$o/native.csv" 2> "$o/convergence.csv";python "$d/oracle.py" "$o";;
   10|12|15) "$out/drivers/t$t" > "$o/native.csv";"$out/drivers/t${t}_controls" > "$o/controls.csv";python "$d/oracle.py" "$o";;
   9) "$out/drivers/t$t" "$o";python "$src/verification/experiments/nonlinear_graph_time_residual/oracle.py" "$o";python "$d/oracle.py" "$o";;
   *) "$out/drivers/t$t" "$o";python "$d/oracle.py" "$o";;
  esac
  echo "T$t replay$r oracle PASS"
 done
done
