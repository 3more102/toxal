#!/bin/bash
# Invocation from any location: gate.sh /source /exact/static/library.a /fresh/output
set -euo pipefail
src=$(realpath "$1");lib=$(realpath "$2");out=$(realpath -m "$3");[[ ! -e "$out" ]] || { echo 'new output directory required' >&2;exit 2; }
mkdir -p "$out/drivers";export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
names=(optical_oblique_layer_absorption_log p1_discrepancy_3d optical_oblique_log_sensitivity passive_graph_interval_schedule capacity_projection_error_3d optical_log_frequency_sensitivity passive_graph_gradient_box weighted_cell_operator_3d rt1_gap_3d optical_coherent_absorption nonlinear_graph_time_residual passive_graph_relaxation affine_tensor_residual_3d optical_complex_bloch_log affine_residual_envelope passive_graph_spectrum optical_incoherent_transport affine_robin_3d passive_graph_harmonic optical_repeated_stack_log)
for i in $(seq 1 20);do
 t=$(printf '%02d' "$i");n=${names[$((i-1))]};case "$i" in 2|9|13|18)d="$src/verification/$n";;*)d="$src/verification/experiments/$n";;esac
 echo "compile $t $n";c++ -std=c++20 -O2 -ffp-contract=off -I"$src/include" "$d/driver.cpp" "$lib" -pthread -o "$out/drivers/t$t"
 if [[ "$i" == 18 ]];then c++ -std=c++20 -O2 -ffp-contract=off -I"$src/include" "$d/boundary.cpp" "$lib" -pthread -o "$out/drivers/boundary";fi
 for r in 1 2;do
  o="$out/science-$r/t$t";mkdir -p "$o/raw"
  case "$i" in
   2|9|13|18)python "$d/verify.py" "$out/drivers/t$t" "$o/reference";;
   4|7|12)"$out/drivers/t$t" > "$o/results.csv";python "$d/oracle.py" "$o/results.csv";;
   15)"$out/drivers/t$t" "$o/raw";python "$src/verification/experiments/nonlinear_graph_time_residual/oracle.py" "$o/raw";python "$d/oracle.py" "$o/raw";;
   16|19)"$out/drivers/t$t" > "$o/results.csv";python "$d/verify.py" "$o/results.csv";;
   *)"$out/drivers/t$t" "$o/raw";python "$d/oracle.py" "$o/raw";;
  esac
  if [[ "$i" == 18 ]];then "$out/drivers/boundary" > "$o/boundary.csv";tail -n+5 "$o/boundary.csv" | cut -d, -f1-8 > "$o/boundary-science.csv";fi
 done
done
