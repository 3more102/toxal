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
# Reproduce final-generation coupled ROM, UQ and certificate pipeline independently.
for i in 1 2; do
  "$build/toxal_scalar_diffusion_uq_2d_benchmark" >"$out/uq$i.csv"
  python "$src/verification/scalar_diffusion_uq_2d/oracle.py" "$out/uq$i.csv" "$out/uq$i-oracle.csv" >"$out/uq$i.oracle.log"
  "$build/toxal_electrothermal_reduced_basis_3d_benchmark" "$out/rom$i"
  python "$src/verification/experiments/electrothermal_reduced_basis_3d/oracle.py" "$out/rom$i" "$out/rom$i-reference" >"$out/rom$i.oracle.log"
  "$build/toxal_certified_planar_heat_3d_benchmark" "$out/certified-planar$i"
  python "$src/verification/experiments/certified_planar_heat_3d/oracle.py" "$out/certified-planar$i" >"$out/certified-planar$i.oracle.log"
done
cmp "$out/uq1.csv" "$out/uq2.csv"
cmp "$out/uq1-oracle.csv" "$out/uq2-oracle.csv"
for item in summary.csv models.csv mesh_nodes.csv mesh_cells.csv fields.csv training_snapshots.csv training.csv; do cmp "$out/rom1/$item" "$out/rom2/$item"; done
cmp "$out/rom1-reference/reference.csv" "$out/rom2-reference/reference.csv"
for item in attempts.csv cells.csv nodes.csv optical.csv summary.csv oracle-optical.csv oracle-thermal.csv oracle-ledger.csv oracle-continuum.csv; do cmp "$out/certified-planar1/$item" "$out/certified-planar2/$item"; done
# Generation4 material-to-time-domain integration: actual fit feeds driven native solver.
for i in 1 2; do
  "$build/toxal_g4_lorentz_fit_to_drive_benchmark" >"$out/g4-lorentz$i.csv"
  python "$src/verification/experiments/g4_lorentz_fit_to_drive/oracle.py" "$out/g4-lorentz$i.csv" "$out/g4-lorentz$i-oracle.csv" >"$out/g4-lorentz$i.oracle.log"
done
cmp "$out/g4-lorentz1.csv" "$out/g4-lorentz2.csv"
cmp "$out/g4-lorentz1-oracle.csv" "$out/g4-lorentz2-oracle.csv"
# Generation4 wave2 native monitor, adaptive guide and robust cavity studies.
for i in 1 2; do
  "$build/toxal_g4_cpml_shell_benchmark" >"$out/g4-cpml$i.csv"
  python "$src/verification/experiments/optical_cpml_shell_monitor_3d/oracle.py" "$out/g4-cpml$i.csv" "$out/g4-cpml$i-oracle.csv" >"$out/g4-cpml$i.oracle.log"
  "$build/toxal_g4_adaptive_waveguide_benchmark" "$out/g4-waveguide$i"
  python "$src/verification/experiments/adaptive_waveguide_2d/oracle.py" "$out/g4-waveguide$i" >"$out/g4-waveguide$i.oracle.log"
  "$build/toxal_g4_radial_helmholtz_benchmark" "$out/g4-radial$i"
  python "$src/verification/experiments/optical_radial_helmholtz/oracle.py" "$out/g4-radial$i" "$out/g4-radial$i-reference" >"$out/g4-radial$i.oracle.log"
  "$build/toxal_g4_robust_cavity_layout_benchmark" >"$out/g4-robust$i.csv"
  python "$src/verification/robust_scalar_cavity_layout_2d/oracle.py" "$out/g4-robust$i.csv" "$out/g4-robust$i-oracle.csv" >"$out/g4-robust$i.oracle.log"
done
for f in g4-cpml g4-robust; do cmp "$out/${f}1.csv" "$out/${f}2.csv"; cmp "$out/${f}1-oracle.csv" "$out/${f}2-oracle.csv"; done
for item in cells.csv history.csv nodes.csv summary.csv oracle-elements.csv oracle-modes.csv oracle-overlap.csv; do cmp "$out/g4-waveguide1/$item" "$out/g4-waveguide2/$item"; done
for item in summary.csv fields.csv; do cmp "$out/g4-radial1/$item" "$out/g4-radial2/$item"; done
cmp "$out/g4-radial1-reference/reference.csv" "$out/g4-radial2-reference/reference.csv"
# Generation4 wave3 independent references: branch tracking, continuation, sheet-charge, flux.
for i in 1 2; do
  "$build/toxal_g4_cavity_tracking_benchmark" "$out/g4-tracking$i"
  python "$src/verification/experiments/scalar_cavity_tracking_2d/oracle.py" "$out/g4-tracking$i" >"$out/g4-tracking$i.oracle.log"
  "$build/toxal_g4_kerr_branch_benchmark" "$out/g4-branch$i"
  python "$src/verification/experiments/kerr_helmholtz_branch_1d/oracle.py" "$out/g4-branch$i" "$out/g4-branch$i-reference" >"$out/g4-branch$i.oracle.log"
  "$build/toxal_g4_semiconductor_sheet_benchmark" >"$out/g4-sheet$i.csv"
  python "$src/verification/semiconductor_sheet_charge_1d/oracle.py" "$out/g4-sheet$i.csv" "$out/g4-sheet$i-oracle.csv" >"$out/g4-sheet$i.oracle.log"
  "$build/toxal_g4_electrothermal_budget_benchmark" >"$out/g4-adapt-budget$i.csv"
  python "$src/verification/adaptive_electrothermal_budget_3d/oracle.py" "$out/g4-adapt-budget$i.csv" "$out/g4-adapt-budget$i-oracle.csv" >"$out/g4-adapt-budget$i.oracle.log"
  "$build/toxal_g4_equilibrated_flux_benchmark" "$out/g4-flux$i"
  python "$src/verification/experiments/equilibrated_flux_3d/oracle.py" "$out/g4-flux$i" >"$out/g4-flux$i.oracle.log"
done
for f in audits.csv candidates.csv cells.csv eigen.csv fields.csv groups.csv matches.csv nodes.csv oracle-assignment.csv oracle-audits.csv oracle-eigen.csv oracle-margins.csv oracle-provisional.csv oracle-scores.csv provisional.csv summary.csv; do cmp "$out/g4-tracking1/$f" "$out/g4-tracking2/$f"; done
for f in summary.csv points.csv fields.csv cells.csv attempts.csv; do cmp "$out/g4-branch1/$f" "$out/g4-branch2/$f"; done
for f in reference.csv folds.csv three_roots.csv; do cmp "$out/g4-branch1-reference/$f" "$out/g4-branch2-reference/$f"; done
cmp "$out/g4-sheet1.csv" "$out/g4-sheet2.csv"; cmp "$out/g4-sheet1-oracle.csv" "$out/g4-sheet2-oracle.csv"
cmp "$out/g4-adapt-budget1.csv" "$out/g4-adapt-budget2.csv"; cmp "$out/g4-adapt-budget1-oracle.csv" "$out/g4-adapt-budget2-oracle.csv"
for f in cells.csv faces.csv nodes.csv oracle-cells.csv oracle-faces.csv oracle-summary.csv summary.csv; do cmp "$out/g4-flux1/$f" "$out/g4-flux2/$f"; done
# Generation4 wave4 discrete coupled certificate and native coarse solvers.
for i in 1 2; do
  "$build/toxal_g4_electrothermal_certificate_benchmark" "$out/g4-coupled-cert$i"
  python "$src/verification/experiments/electrothermal_discrete_certificate_3d/oracle.py" "$out/g4-coupled-cert$i" "$out/g4-coupled-cert$i-reference" >"$out/g4-coupled-cert$i.oracle.log"
  python "$src/verification/experiments/electrothermal_discrete_certificate_3d/rational_oracle.py" "$out/g4-coupled-cert$i" "$out/g4-coupled-cert$i-rational" >"$out/g4-coupled-cert$i.rational.log"
  "$build/toxal_g4_recycled_coarse_cg_benchmark" "$out/g4-recycle$i"
  python "$src/verification/experiments/recycled_coarse_cg/oracle.py" "$out/g4-recycle$i" >"$out/g4-recycle$i.oracle.log"
  "$build/toxal_g4_amg_strong_block_benchmark" >"$out/g4-amg-block$i.csv"
  python "$src/verification/amg_strong_block/oracle.py" "$out/g4-amg-block$i.csv" "$out/g4-amg-block$i-oracle.csv" >"$out/g4-amg-block$i.oracle.log"
done
for f in summary.csv fields.csv nodes.csv cells.csv coefficients.csv; do cmp "$out/g4-coupled-cert1/$f" "$out/g4-coupled-cert2/$f"; done
for f in "$out/g4-coupled-cert1-reference/"*.csv; do cmp "$f" "$out/g4-coupled-cert2-reference/$(basename "$f")"; done
for f in "$out/g4-coupled-cert1-rational/"*.csv; do cmp "$f" "$out/g4-coupled-cert2-rational/$(basename "$f")"; done
for f in augment.csv basis.csv inverse.csv matrix.csv oracle-inverse.csv oracle-solves.csv oracle-spd.csv solutions.csv summary.csv; do cmp "$out/g4-recycle1/$f" "$out/g4-recycle2/$f"; done
cmp "$out/g4-amg-block1.csv" "$out/g4-amg-block2.csv"; cmp "$out/g4-amg-block1-oracle.csv" "$out/g4-amg-block2-oracle.csv"
# Final Generation4 native partitioned CPU and finite/continuous-model uncertainty studies.
for i in 1 2; do
  "$build/toxal_g4_partitioned_csr_benchmark" "$out/g4-partition$i"
  python "$src/verification/experiments/partitioned_csr/oracle.py" "$out/g4-partition$i" "$out/g4-partition$i-reference" >"$out/g4-partition$i.oracle.log"
  mkdir -p "$out/g4-model-uq$i"
  "$build/toxal_g4_model_uncertainty_benchmark" "$out/g4-model-uq$i"
  python "$src/verification/experiments/scalar_model_uncertainty_1d/oracle.py" "$out/g4-model-uq$i" >"$out/g4-model-uq$i.oracle.log"
  "$build/toxal_scalar_cavity_uncertainty_box_2d_benchmark" >"$out/g4-box$i.csv"
  python "$src/verification/scalar_cavity_uncertainty_box_2d/oracle.py" "$out/g4-box$i.csv" "$out/g4-box$i-oracle.csv" >"$out/g4-box$i.oracle.log"
  python "$src/verification/scalar_cavity_uncertainty_box_2d/test_oracle.py" "$out/g4-box$i.csv" >"$out/g4-box$i-corrupt.log"
done
for f in summary.csv samples.csv permutation.csv cg.csv cg_fields.csv; do cmp "$out/g4-partition1/$f" "$out/g4-partition2/$f"; done
for f in reference.csv cg_reference.csv; do cmp "$out/g4-partition1-reference/$f" "$out/g4-partition2-reference/$f"; done
for f in states.csv moments.csv independent.csv; do cmp "$out/g4-model-uq1/$f" "$out/g4-model-uq2/$f"; done
cmp "$out/g4-box1.csv" "$out/g4-box2.csv"; cmp "$out/g4-box1-oracle.csv" "$out/g4-box2-oracle.csv"
# Verify installed, relocated dependency propagation and exact CSR results.
CMAKE_BIN="$cmake_bin" CTEST_BIN="$ctest_bin" bash "$src/verification/experiments/installed_parallel_consumer/verify.sh" "$build" "$out/installed"
(
 cd "$out"
 sha256sum run1/*.csv oracle.csv ctest.log installed/ctest.log installed/repeat.log optical-electrothermal1/*.csv optical-electrothermal1/*.vtk optical-electrothermal-reference/*.csv scalar-cavity1/*.csv uq1.csv uq1-oracle.csv rom1/*.csv rom1-reference/*.csv certified-planar1/*.csv g4-lorentz1.csv g4-lorentz1-oracle.csv g4-cpml1.csv g4-cpml1-oracle.csv g4-robust1.csv g4-robust1-oracle.csv g4-waveguide1/*.csv g4-radial1/*.csv g4-radial1-reference/*.csv g4-tracking1/*.csv g4-branch1/*.csv g4-branch1-reference/*.csv g4-sheet1.csv g4-sheet1-oracle.csv g4-flux1/*.csv g4-adapt-budget1.csv g4-adapt-budget1-oracle.csv g4-coupled-cert1/*.csv g4-coupled-cert1-reference/*.csv g4-coupled-cert1-rational/*.csv g4-recycle1/*.csv g4-amg-block1.csv g4-amg-block1-oracle.csv g4-partition1/*.csv g4-partition1-reference/*.csv g4-model-uq1/*.csv g4-box1.csv g4-box1-oracle.csv > SHA256SUMS
)
