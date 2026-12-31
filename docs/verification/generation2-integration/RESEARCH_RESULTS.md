# Generation 2 — numerical research evidence (individual review branches)

The table summarizes scoped experiments that passed their standalone numerical and native regression gates. Results apply only to the declared synthetic mathematical models. Ratios are observed on specified benchmarks, not guarantees or physical measurements. The integrated-tree CTest evidence is separate from each feature's proof. No GPU hardware is claimed.

| Feature | Scoped evidence | Key limitation |
|---|---|---|
| T01 reordered electrothermal transfer | 288 native solves, >2.38M independent comparisons; exact-mesh conservation | identical meshes only |
| T02 Cartesian-to-tetrahedral transfer | 90 qualified native configurations; relative nodal reference discrepancy 1.42e-15, thermal max 6.35e-9 K | declared Cartesian heat / P1 tetrahedra, not arbitrary optical scattering |
| T03 condensed quadratic 1D FEM | 594 runs; 323× smaller L2 error at same mesh in a manufactured case | 1D scalar problem |
| T04 energy-weighted adaptive residual | 720 solves; 980,352 independent comparisons | not a universal error bound |
| T05 safeguarded shifted IC0 | 198 attempts; 9 recovered strict-factor breakdowns | original matrix residual checked, default strict unchanged |
| T06 reliable GMRES restart | 3,240 native solves; 57 recovered exact-certified cases | finite precision stagnation remains possible |
| T07 bounded CPU CSR multiplication | 432 calls bit-identical to serial; one measured workload 3.09× faster, repeat 0.90× | startup overhead, no GPU or universal speedup |
| T08 1D open Yee boundary | 441,720 accepted time steps; numerical refinement reduced specified reflection 264× | finite interval, not PML |
| T09 periodic 3D Yee | 330 configurations, 123.42M cell-time updates; specified phase error 16.1× lower on refinement | homogeneous periodic dielectric |
| T10 3D split-field PML | 195 configurations; coarse oblique outgoing-reference difference energy 4.309e-5→1.369e-9 | finite periodic backing; not pure reflected power or unconditional stability |
| T11 waveguide modal tracking | 240 eigensolves, 50,288 checks; ambiguous split/merge withheld | fixed common mesh, scalar modes |
| T12 bounded optical inverse design | 18/18 held-out means improved; sampled 4-layer dense mean reflectance 1.398835%→0.0108069%; 16 stationary, 2 capped | local scalar lossless dielectric problem, no global optimum |
| T13 stationary thermal discrete adjoint | 1,458 solves including reference; two solves vs 200 for a particular FD suite | fixed linear objective, anchored scalar cellwise problem |
| T14 continuous thermal layout optimization | 407 trial designs per pass validated, 2,442 actual solves; three-group mean rise 22.78% lower | two larger runs capped, no manufacturing/global claim |
| T15 semiconductor continuation | 15,288 native calls; difficult stress success 371→384/384 | extra Newton cost, equilibrium only |
| T16 static semiconductor terminal response | 4,628 equilibrium solves, 712 tangent RHS; ~1023× analytic error reduction under n16→512 refinement | no transport/AC measurement |
| T17 classical thermal reduced basis | 348 full FEM solves, 312 online queries; 36/36 in-domain high-rank held-out accepted, max nodal difference1.718e-5 K; rank2 rejects33 unreliable cases; observed34.6–381.8× online speed with training cost | residual-qualified classical ROM, not neural or continuum accuracy certificate |
| T18 stationary thermoelastic coupling | 27 coupled scenarios / 54 converged subsolves; max independent temperature discrepancy 1.774e-10 K, displacement 2.304e-18 m | one-way same-mesh P1 projected stress, synthetic constraints |
| T19 Nedelec numeric scale covariance | 45 native tests, 7,038 independent comparisons and 54 actual native cross-module solves per pass, 909 old failures corrected | mathematical scales only, no physical device or coupled experiment |
| T20 integrated reproducibility | **139/139 CTest targets passed**, including 767/767 aggregate native unit functions; installed SDK consumer independently passed 196,608 exact integer/bit comparisons; 18 cross-module configurations repeated exactly | numerical integration gate, not universal or hardware certification |

## Final combined-tree evidence

All 19 individual generation-two research tracks are present in the final combined tree on the earlier verified generation-one combined baseline. This is the 20th integrated verification lane, not a separate physical model. The exact preceding public integration wave is `bc8c731fcfdfd595bdd4739f2b3aafd4a466953e` (tree `901df558ba3b5cc4a76fc172c68dbdb84c458097`). The final integration preserved the reduced forward FEM assembly and constraint-elimination overflow checks while enabling the full constrained operator for the discrete adjoint. Actual combined thermal native tests (23/23) and independent SciPy trial comparisons passed, along with the full configured native core regression suite. The 271 initial, 166 incremental and 62 final incremental Ninja build actions completed. Final CTest real time 95.36 s observed under shared CPU with three jobs. The aggregate target executed 767 tests and zero failures; 139 CTest targets passed overall.

The additional native Cartesian-to-thermal-to-elastic cross experiment runs three mesh sizes, three constraint patterns and two heat representations. The separately executed full native binary produced identical CSVs twice; independent maximum discrepancies: temperature 1.78863502e-9 K, generated heat 2.84217094e-14 W, wall power 7.57083285e-11 W, free equation balance 4.13211132e-13 W, projected temperature exactly equal, stress 3.55271368e-15 Pa and strain energy 1.38777878e-16 J. The genuine T18 wrapper uses the declared mapped cell-average source; the exact assembled-load path is explicitly separate. The new CTest cross target passed.

Actual CMake installation, relocation and downstream standalone `find_package(TOXAL)` were also tested on Linux GNU 14.2 / CMake 4.5.2. The installed library matched producer SHA-256 `75ac24fd3d6d75b581526be491d02aaf1c1f0b098c6d020975f91d81839c88b7`; Threads dependency and C++20 propagated, with actual 1/2/4/8/16/32 workers. Installed CTest and repeat produced 196,608 exact row comparisons. See `verification/experiments/installed_parallel_consumer/verify.sh` for reproducing this check.

No unresolved numerical result is counted as successful. No universal convergence, production readiness, hardware or physical certification is implied. Standalone source, native tests, independent numerical references and reproduction scripts are retained on the corresponding public review branches. The independent references use analytic equations, arbitrary-precision arithmetic and SciPy sparse/convex solvers as appropriate; none validate an actual manufactured device.
