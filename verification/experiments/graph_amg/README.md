# G3T12 — native graph algebraic multigrid for stationary scalar diffusion

Exact public integrated generation 2 base:
3more102/toxal review/generation2-all20-integrated-20261231
commit 5a0fc07bf81ccd755e3569d13e3f9ad79a23277b,
tree 8d95ed4b6c79b7951832eac78a4495347246a8ca.
Apply feature.patch on that checkout. No remote writes.

The native existing FVM Cartesian geometric multigrid is distinct: it needs
structured dimensions and a nearest-neighbor stencil. New graph AMG supports
anchored symmetric diffusion M-matrices without requiring geometry/ordering.
It certifies exact binary64 row diagonal dominance and component anchoring,
constructs connected strongest-conductance aggregates, a rounded Galerkin
coarse graph, transpose restriction, symmetric GS, bounded dense Cholesky
(or SGS if the level cap stops before a small terminal), and native certified
CG with one reused hierarchy. Does not claim all SPD matrices or general FEM
operators with positive off-diagonals. Coarse rounding that destroys the
certificate is rejected. Existing solver APIs unchanged.

Synthetic graph study uses
16²,32²,64²,128² unknown grids (256..16,384 nodes), 1,216..81,408 nonzeros.
Uniform five-point Dirichlet discrete Laplacian with manufactured sine RHS
and exact continuum solution; second case uses integer 1..8 conductances,
ground anchors and deterministic node permutation (no geometric coordinates
passed to AMG). Independent SciPy reconstructs every coefficient from
coordinates/weights, solves each sparse system and verifies native residuals,
analytic discrete solution and uniform continuum convergence.
Standalone 25x25 V-cycle inverse tested via all 25 unit vectors:
max asymmetry 2.776e-17, min eigenvalue 0.120631, max1.481894.
This is a numerical check of one fixed cycle, not a universal proof by test.

- 65/65 original scoped CSR/parallel/CG tests passed. New API baseline compile
  red was absence of header; candidate 69/69 at O2 and fresh O1.
- 24 actual native CG, IC0-CG, AMG-CG solves per pass, all converged. Two
  passes 48 solves plus 50 inverse applications. All 7 deterministic
  native/reference CSV byte-identical; every matrix reconstructed exactly;
  maximum AMG field error vs SciPy 1.967e-11; all true residuals independently
  checked against native reported norms and stopping tolerance.
- Uniform continuum nodal RMS error 1.514473e-3 to2.490587e-5, ~60.81x
  with refinement. This sine is an exact Laplacian eigenvector: ordinary
  CG takes only one iteration. Do not claim AMG is best for this RHS.
- Permuted heterogeneous128²: ordinary CG638, IC0-CG242, AMG-CG51 iterations,
  12.51x and4.75x fewer respectively. AMG level count32, terminal 126
  unknowns (bounded SGS fallback), operator complexity1.70935. Graph
  hierarchy memory tracked native allocation peak3,617,301B vs
  IC0 1,306,670B and ordinary CG524,288B. Profiles exclude RSS/allocator
  metadata and input matrix allocations.
- First O2 shared-system wall time AMG1.294s vs IC0 .806s and CG .593s:
  slower despite iterations. Fresh O1 wall time AMG .327s vs IC0 .759s
  and CG .497s: faster in that measured run. Wall timing varies under
  shared CPU load; no universal speedup claim.
- Dense terminal never exceeds64. Fine graph reaches level cap; this is
  intentional. Options support bounded aggregate size, terminal size and
  max levels; separate tuning sensitivity is included with exact
  manufactured field/error check.

Reproduction:
  ./build.sh /path/to/exact-patched-checkout build O2
  build/native-tests
  build/benchmark raw
  OPENBLAS_NUM_THREADS=1 python oracle.py raw
  MPLBACKEND=Agg python plots.py raw plots
  g++ -std=c++20 -O2 -pthread -I/path/to/exact-patched-checkout/include tune.cpp build/libnative.a -o build/tune
  build/tune
CMake registration authored; direct native compiler verified. Not general
multiphysics, device/hardware, GPU, fabrication, or physical certification.

Fine permuted 128² graph tuning (5 options per O2/fresh O1, all 10 actual
solves converge): aggregate2/max12 gives39 iterations (vs default51, IC0242,
ordinary CG638), at tracked peak5.098MB, while aggregate8/max8 uses63
iterations and2.865MB (20.79% lower tracked peak than default3.617MB);
aggregate4/max12 preserves51 iterations with3.342MB (7.62% lower).
All deterministic tuning columns, including exact manufactured field maximum
error <=1.945e-11, are identical across modes; cost varied. These are
controlled tradeoffs, not speed guarantees. Total retained native solves
58 (48 primary +10 tuning) and 50 standalone diagnostic inverse application
columns, plus native tests. Earlier pilot tune measurements excluded.
