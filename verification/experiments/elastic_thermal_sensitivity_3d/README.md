# Exploratory native prescribed thermoelastic response adjoint (3D)
Public baseline: 3more102/toxal feature/box-study-verify-20261214, commit
4fb27c9f09b0ed665d3190a391f41fe014cf5edc, tree
6bb46251c75b9f27cdb414ecf8e1dcaae7b7e28f.
No remote writes. Existing prescribed thermal eigenstrain solver and conduction
adjoint are not reproduced; this is a distinct fixed elastic operator sensitivity
to independent alpha and delta-T cell inputs.

Native fixed elastic stiffness assembled once per sensitivity evaluation and
used for both linear solves. Strict IC(0) uses native CachedConjugateGradient
when selected (tested); Jacobi benchmark used native ordinary CG. Fixed
prescribed DOFs contribute to primal objective, adjoint homogeneous. Full
primal result kept unchanged; all cell derivatives computed with exact local
P1 load contraction. Exceptions for missing arrays, invalid weights and
nonconverged solve. Supports zero objective and fully prescribed mesh.

Three ideal numerical modes on 1 x .25 x .25 m coupon, all transverse
displacements restrained. Uniform E1200 Pa, nu=.25, alpha=.002/K, deltaT5 K.
Layered right half E2400 Pa, nu=.3, alpha=-.001/K, deltaT=2+6x K evaluated
at cell centroid. Left axial restraint; tip-free objective mean axial
displacement. Third mode has nonzero prescribed axial ends at .1 m,
including fixed-DOF weights and small internal objective weights.
These are synthetic material parameters and constrained mathematical fixtures,
not physical design data.

9 cases, 24/192/1536 tetrahedra, O2 results:
- 12/12 original native tests, 16/16 candidate native scoped tests.
  Baseline new API compile failure is feature absence, not an old regression.
- 288 native and independently assembled SciPy central differences per pass,
  603 actual native linear solves per pass including 9 ordinary forward
  controls. Every legacy forward displacement exactly matched.
- Independent errors: displacement 8.673e-14 m, adjoint 1.883e-15,
  dJ/dalpha 1.891e-14, dJ/ddeltaT 3.819e-18. Native central FD maximum
  discrepancy 3.241e-12, independent central FD 1.187e-12.
- Uniform reference J=1/60 m, grouped dJ/dT=.003333333 m/K,
  grouped dJ/dalpha=8.333333 m K. All 3 mesh levels satisfy exact affine
  reference to numerical precision.
- Two-layer continuum J=-.000202380952 m, coarse J=-.000198398983 m,
  fine J=-.000202326574 m. Absolute error 3.982e-6 -> 5.438e-8 m
  (73.2x); grouped dJ/dT exact .000738095238 m/K.
- All 48 parameters of 24-cell mesh: two actual native adjoint evaluations
  vs 96 central-difference solves. The 1536-cell derivative array contains
  3072 coefficients; its benchmark tests only 24 selected central differences
  (48 solves). No claim of benchmarking all 3072 FD parameters.
- Measured first pass fine cases 9.9–45.5ms (adjoint) and 1.23–1.28s
  (48 finite-difference simulations); tracked peak 491462B in free-tip
  adjoint, 582832B FD including one copied perturbed model. Ordinary C++ new
  accounting, not RSS. Shared-system timings are noisy, not guaranteed.

Reproduce:
  ./build.sh /path/to/exact-checkout-with-feature-patch build O2
  build/native-tests
  build/benchmark raw
  OPENBLAS_NUM_THREADS=1 python oracle.py raw
  MPLBACKEND=Agg python plots.py raw plots
CMake test addition authored; direct native compiler is verified.
No heat-equation differentiation, shape derivative, elastic moduli gradient,
coupled nonlinear material, hardware or physical claim.

Fresh independently cloned O1 pass and O2 pass both passed 16/16 native scope.
18 sensitivity cases, 576 native central differences and 1206 actual native
linear solves in aggregate (including 18 legacy controls); 6 deterministic
native/oracle CSV files byte identical across compiler optimization levels.
The native unit tests additionally exercise all-cell IC(0) finite differences.
