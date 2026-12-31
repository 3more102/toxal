# G3T14 — persistent CPU overlapping additive Schwarz
Exact public integrated G2 source 3more102/toxal
review/generation2-all20-integrated-20261231 commit
5a0fc07bf81ccd755e3569d13e3f9ad79a23277b, tree
8d95ed4b6c79b7951832eac78a4495347246a8ca. Apply feature.patch.
Dedicated source/PR/branch search no prior Schwarz implementation; distinct
from graph AMG, ILU0 and CPU-parallel SpMV. No worker remote writes.

User controls one contiguous core label per DOF, graph overlap 0..2,
local factor max 1..512, actual CPU workers1..32 including caller. Exact
symmetric matrix required and local principal SPD Cholesky validated.
Global SPD remains caller responsibility; CG checks true residual and
curvature. Each local block stores packed lower factor. One persistent
worker team per solve executes local factorization and repeated local
substitution. Fixed ascending global-block scatter/gather, no concurrent
output writes, no restricted prolongation. Failure of partial launch or
parallel factorization shuts down and joins all started workers. Non-nearest
rounding uses a single participant. None/IC0 solver paths untouched.

Numerical fixture: 16²,32²,64² anchored diffusion grid, positive integer
conductances1 (uniform), or1..8 heterogeneous, 8x8 core blocks, graph
overlap 0/1/2. Uniform analytic continuum combines two sine modes;
heterogeneous uses manufactured exact discrete field. Independent SciPy
reconstructs all matrix coefficients and solves original systems; verifies
true residuals, core/expanded cardinalities, packed local factor counts,
and separately constructs exact 36x36 full additive Schwarz inverse using
independent overlap graph and dense local solve, all columns tested.

- 65/65 original scoped native tests. Baseline new API compile-red; final
  candidate 69/69 at O2 and independently fresh O1, including parallel
  local-factor failure shutdown and iteration-limit true residual audit.
- 42 actual native solves per pass, all converge; 84 primary native solves
  across two final passes plus 144 standalone inverse column actions.
  Seven deterministic native/independent CSVs byte-identical. Ordinary
  global CG/IC0 controls unchanged. Pilot per-call thread version excluded.
- Independent all-matrix exact reconstruction, max Schwarz field error
  2.1302e-11, relative true residual max9.975e-11 across all methods.
  Full 36x36 independent inverse discrepancy2.22045e-16, asymmetry
  5.55112e-17, min eigenvalue.167258657 positive; this verifies one
  concrete action, not a universal test-based SPD proof.
- Fine heterogeneous64²/4096 nodes/20,224 nonzeros/64 core blocks:
  ordinary CG363, IC0CG92, no-overlap Schwarz115, overlap1 Schwarz81,
  overlap2 Schwarz63. All overlap1 1/4/8 actual worker results bitwise
  identical including iteration count and original residual.
- Uniform two-sine RHS is a sum of exact discrete eigenvectors, so
  ordinary CG requires only2 iterations on n64. Do not claim Schwarz
  beats this special RHS. Uniform continuum RMS overlap1:
  .00189659→.000123385 (15.37× with refinement).
- Fine overlap1 packed local factors274,560 values, overlap2 492,340,
  no-overlap133,120. O2 tracked peak ordinary CG131,072B, IC0325,678B,
  no-overlap1,267,253B, overlap1 workers1/4/8 2,445,877/2,446,093/
  2,446,381B, overlap2 4 workers4,241,101B. Thread-safe tracking of
  ordinary C++ new/new[] only, excludes input matrix, RSS, allocator
  metadata, native thread stacks and explicit malloc/overalignment.
- O2 fine heterogeneous overlap1 workers1/4/8 600.1/328.0/322.2ms,
  ~1.86x measured parallel versus serial, but global IC0 91.5ms
  remains faster on this numerical fixture. Fresh O1 same case
  205.4/853.5/611.5ms (parallel slower under shared CPU load);
  no universal speedup. Uniform O1 overlap1 workers1/4/8
  239.0/236.9/97.5ms ~2.45x serial vs8. Thread startup now one
  bounded team per solve (workers-1 children), reused during factor
  build and all inverse applications.

Reproduction:
  ./build.sh /path/to/exact-with-feature-patch build O2
  build/native-tests
  build/benchmark raw
  OPENBLAS_NUM_THREADS=1 python oracle.py raw
  MPLBACKEND=Agg python plots.py raw plots
CMake source and test registration authored, native direct C++20 compiler
verified. No GPU, physical certification, coarse-grid correction, automatic
partitioner or guarantee on arbitrary SPD distributions.
