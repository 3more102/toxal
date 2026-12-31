# Case137 — stationary native 3D scalar thermoelastic transfer

Exact public starting point: 3more102/toxal, feature/box-study-verify-20261214,
commit 4fb27c9f09b0ed665d3190a391f41fe014cf5edc,
tree 6bb46251c75b9f27cdb414ecf8e1dcaae7b7e28f.
Apply feature.patch on that checkout. No remote writes performed.

The new native entry point solves the thermal P1 system, refuses an arbitrary
temperature gauge, transfers exact element-average P1 temperature changes
relative to each material's stress-free reference, then solves the native
elastic P1 system. Both stages must converge. No temperature field overrides
the supplied mechanical problem. Material domains may have independent k,
E, nu, alpha and temperature reference. Includes heat balance and optional
mechanical reactions.

The synthetic 20x5x5mm solid uses restrained transverse displacement
at every node, left axial restraint, free or fixed axial tip, insulated
thermal sides. Uniform control: k=2 W/(m K), E=2GPa, nu=.25, alpha=10 ppm/K,
T=310 K, Tref=300 K. Two-layer cases: right half k=6, E=4GPa, nu=.3,
alpha=20ppm/K, Tref=305. Both ends are held at 300/340 K, with zero source
or 0.5 MW/m^3 uniform volumetric source. The source case has both axial
ends fixed. These are deliberately ideal prescribed displacement constraints,
not an unconstrained coupon or a physical experiment.

Independent reference reconstructs both assembled systems with SciPy sparse
direct solves and tensor engineering-shear elasticity, checks all nodes and
elements, loads, energy, equilibrium, and derives exact piecewise 1D heat and
axial continuum solutions. Native first pass:
- Uniform axial free tip 3.333333 um; constrained transverse normal stress
  -266666.667 Pa; native unit control verifies energy 13.333333 uJ.
- Two-layer free tip 13.642783 um vs analytic 13.642857 um on fine mesh.
  Nodal RMS displacement error 73.533 -> 4.512 nm (16.30x).
- Two-layer source/clamped tip: total heat 0.25 W, stored elastic energy
  1.214328 mJ, mean axial stress -2.642864 MPa vs analytic -2.644433 MPa,
  nodal displacement RMS 27.364 -> 2.045 nm (13.38x).
- Independent maximum discrepancies: temperature 1.774e-10 K,
  transfer 1.163e-10 K, displacement 2.304e-18 m, stress 9.734e-6 Pa,
  reactions 1.2371e-11 N. Native max heat balance defect 1.703e-13 W;
  net reaction sum 1.115e-13 N. These are numerical comparisons only.
- n16: 425 nodes, 1536 tetrahedra; measured first-pass 19.4–35.6 ms,
  tracked peak 1,001,696 bytes (ordinary C++ allocation requests only,
  excludes allocator metadata/RSS). Timing noisy, no performance guarantee.
- Existing native scoped tests 38/38; new entry point absent on baseline
  (compile failure); candidate 42/42 including four new regressions.

Reproduction (Linux C++20 GCC, Python3 NumPy SciPy matplotlib):
  ./build.sh /path/to/exact-patched-checkout build O2
  build/native-tests
  build/benchmark raw
  OPENBLAS_NUM_THREADS=1 python oracle.py raw
  MPLBACKEND=Agg python plots.py raw plots

CMake source/test registration authored but not CMake-configure certified.
Native direct compilation is the measured path. This is software simulation,
not hardware evidence, not complete project-wide test coverage,
not bidirectional, radiation, contact, nonlinear or transient multiphysics.

Final replay: two O2 and one fresh O1 pass, 27 coupled cases (54 converged
subsolves), all four numerical CSVs byte identical, all three independent
oracles pass. Fresh candidate scope passed 42/42. Recorded timing/heap
measurements are separate from deterministic outputs.
