# G3T13 — native matrix-free P1 scalar stationary diffusion

Exact public integrated G2 base: 3more102/toxal
review/generation2-all20-integrated-20261231
commit 5a0fc07bf81ccd755e3569d13e3f9ad79a23277b,
tree 8d95ed4b6c79b7951832eac78a4495347246a8ca.
Apply feature.patch. No remote write.

New P1 factorized operator stores weighted gradients (nine numbers per
tetrahedron) and Robin rank-one quadrature, not local matrices or globally
assembled CSR. Actual matrix-vector action uses differences, local gradient
contraction and cell scatter; real Jacobi diagonal, exact fixed lifting,
native source and gauge validation. Shared native CG core now accepts a
fixed operator action without dummy CSR; ordinary CSR and IC0 code retained.
Scope one positive cellwise isotropic conductivity; supports source
callbacks and cell source, assembled loads, Dirichlet vertices/faces,
Neumann, Robin and compatible pure-Neumann gauges. No spatial material
callbacks, tensor, IC0 on matrix-free path, transient, Maxwell or GPU.
Ordinary binary64 element scatter, not extreme-range exact arithmetic.

Synthetic ideal stationary conduction study: 1 x .5 x .5 m, axial n=4,8,16,24,
transverse n/2. 96..20736 tetrahedra, final 4225 nodes.
Case0 k=2, q=40, T endpoints300/310 K, sides insulated; exact quadratic
T=300+10x+10x(1-x). Case1 k=2/6 and q=30/10 by half, same Dirichlet;
case2 k=2/6, q15, left300 K, right Robin h4 ambient320, bottom outward
flux1 and other sides insulated. Independent affine tetrahedral SciPy
assembly including exact constant Robin face mass and Neumann loads
checks all nodes and true free residuals. Native source-term quadrature
and validated boundary handling shared, independent oracle explicitly
does not reuse native matrix.

Evidence:
- Baseline 88/88 original scoped tests; new API compile-red due absence
  of feature. Candidate 92/92 tests O2 and independently fresh O1.
- 24 native paired solves per candidate pass, all converged. Two passes
  48 solves plus 12 pristine baseline CSR controls =60 actual final solves.
  All five deterministic CSVs exact O2/O1. Pristine baseline 17,616
  indexed node rows (all CSR fields) and 12 CSR summary rows match
  candidate assembled path exactly.
- Independent maximum matrix-free field error2.7413e-9 K, CSR field
  error2.7420e-9 K, maximum matrix-free vs CSR difference1.2222e-11 K.
  All fixed values exact, max relative independent free residual9.618e-12.
  Uniform quadratic nodal solution is exact to solve precision; actual
  P1 interpolated cell-centroid RMS 0.131504 K ->0.003652888 K (36x).
  This is interpolation/discretization convergence, not claimed physical
  thermal measurement.
- Fine 20,736-cell CSR/O2 peak tracked C++ allocation 11,291,848 B
  (cases0/1) and 11,731,112 B (case2), matrix-free 2,206,631 B and
  2,200,639 B (80.46% /81.24% lower). Peak excludes allocation overhead,
  explicit malloc/alignment and input fixture/RSS. Identical iteration
  counts95/113/146, actual operator actions98/116/149 (lifting, CG initial
  action, direction actions and true residual). Volume factors20736
  each, mixed case Robin864 rank-one samples.
- Fine O2 measured assembled45.3–46.9ms, matrix-free60.3–80.4ms.
  Fresh O1 assembled65.2–179.9ms, matrix-free74.5–214.0ms; timings vary
  on shared CPU. No universal acceleration, numerical precision or
  hardware/physical certification claims.

Reproduce on exact checkout:
  ./build.sh /path/to/exact-patched-checkout build O2
  build/native-tests
  build/benchmark raw
  OPENBLAS_NUM_THREADS=1 python oracle.py raw
  MPLBACKEND=Agg python plots.py raw plots
Pristine control:
  ./build.sh /path/to/exact-base baseline-out O2
  baseline-out/native-tests
  g++ -std=c++20 -O2 -pthread -I/path/to/exact-base/include baseline.cpp baseline-out/libnative.a -o baseline-out/baseline
  baseline-out/baseline raw-base
CMake test registration authored; direct compiler verification measured.
