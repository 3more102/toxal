# G3T11 — sparse safeguarded ILU(0) for native nonsymmetric Krylov solvers

Exact public G2 integrated base 3more102/toxal,
review/generation2-all20-integrated-20261231,
commit 5a0fc07bf81ccd755e3569d13e3f9ad79a23277b,
tree 8d95ed4b6c79b7951832eac78a4495347246a8ca. Apply feature.patch.
Existing native shifted IC(0) is symmetric CG-only, and graph AMG is separate.
No existing ILU(0) branch or matching PR found. No remote writes.

Native natural-order ILU(0) row equilibrates by maximum absolute row entry,
then performs sparse elimination only in original off-diagonal pattern.
Diagonal slots retained or inserted only in safeguard mode. Strict mode
rejects missing/tiny (<1e-6 row-relative) pivot. Guard mode replaces tiny
pivots with signed 1e-6 in preconditioner only. No permutation/fill or
original-system shift. Reused fixed sparse triangular solves integrate
into actual native restarted GMRES and BiCGSTAB as right preconditioners.
True original residual certification is retained. New diagnostics include
stored factor pattern, modified pivots, minimum relative pivot and maximum
lower multiplier, not a condition-number guarantee.

Synthetic nondestructive mathematical study: scalar upwind advection-
diffusion grid16²,32²,64², zero exterior boundary, diffusion1 or
heterogeneous integer1..12, positive upwind x/y advection coefficients
(0.5,4,12 and 0.3 times that in y). Manufactured exact grid field
sin(pi*x)sin(pi*y)+0.1sin(7x+3y), RHS native matrix times field.
Independent SciPy reconstructs every grid coefficient and direct solution,
computes original residual on returned iterate including failure; independent
dictionary no-fill ILU reconstructs factor action. This is a generic numerical
linear algebra fixture, not a new PDE, fluid, physical or hardware capability.

Results:
- 91/91 original scoped native tests; new header compile-red before feature.
  Candidate 95/95 O2 and fresh independently cloned O1.
- 36 ordinary Krylov attempts and6 guarded weak/missing pivot solves per
  candidate pass =84 actual native attempts across two passes. 18 ordinary
  ILU0 and6 guarded converged each pass, 17/18 Jacobi controls converged.
  One difficult Jacobi BiCGSTAB failure is explicitly retained.
- 18 pristine baseline Jacobi runs, 16,128 node rows and18 summary rows
  exactly unchanged in candidate. Total retained final native runs102,
  including two expected Jacobi failures and the pristine baseline failure.
  Six deterministic candidate raw/reference files byte-identical O2/O1.
- Independent ILU action max difference2.22045e-16, maximum converged
  field discrepancy1.82867e-10, repeated factor diagnostics identical.
- Fine4096 unknowns/20,224 nonzeros: GMRES case1 Jacobi471 -> ILU0 25
  steps (18.84x), case2 473 ->45 (10.51x). O2 measured case1
  159.351 ->15.832ms, case2 347.339 ->68.310ms; O1 measured
  129.471 ->15.267ms and188.285 ->27.178ms. Fine case1 Jacobi
  BiCGSTAB fails after28 with true residual10,223.436; ILU0 converges
  after16 with true residual3.6841e-10. Case2 BiCGSTAB102 ->21.
- Fine case2 tracked peak allocation GMRES1,153,293 ->1,542,420B and
  BiCGSTAB327,727 ->716,855B. Input matrix, allocator metadata,
  explicit over-aligned allocations and RSS excluded. Factor stored
  20,224 values, zero guarded pivots in ordinary matrix cases. O2
  BiCGSTAB case2 13.133->9.326ms; case0 12.571->14.608ms slower.
  Shared CPU timings vary; no universal speed guarantee.
- Guarded 2x2 missing and +/-1e-12 diagonal pivots: all6 native
  GMRES/BiCGSTAB cases converge, exactly one pivot modified each, max
  independent original residual1.462625e-12, max solution error5.134e-13.
  Unit test rejects/does not claim convergence on inconsistent singular
  original system despite guarding. Scale controls1e-80,1,1e80 test
  standalone factor, not universal Krylov scale claims.

Reproduction:
  ./build.sh /path/to/exact-base-with-feature-patch build O2
  build/native-tests
  build/benchmark raw
  OPENBLAS_NUM_THREADS=1 python oracle.py raw
  MPLBACKEND=Agg python plots.py raw plots
Pristine unchanged controls:
  ./build.sh /path/to/exact-base baseline-out O2
  baseline-out/native-tests
  g++ -std=c++20 -O2 -pthread -I/path/to/exact-base/include baseline.cpp baseline-out/libnative.a -o baseline-out/baseline
  baseline-out/baseline raw-base
CMake registration authored; direct native compiler verified. No hardware,
GPU, physical design or universal convergence claim.
