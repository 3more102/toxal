# Generation6 Wave3 integrated numerical qualification

Exact public Wave2 parent commit `db50a22cd431e471d4310d0a6b5c1ed6de904bbd`, tree `431a320d1f51b5f845a049a8944698268154fff6`. Selective native source and tests verified against all 1823 unchanged parent blobs and 42 independently published T15–T20 target blobs, with additive CMake registrations.

Reproduction:

```bash
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
ctest --test-dir build --output-on-failure -j3
bash verification/ci/generation6_wave3_full_core.sh . build/libtoxal_core.a wave3-evidence 2 O2
cmp wave3-evidence/SHA256SUMS verification/ci/generation6_wave3_expected.sha256
```

The full-core six-driver scientific gate links the actual CMake-built library. 40/40 focused native tests including two new integrated interactions, and nine optics test groups including 6681 batch checks passed. Both actual full-core replays generated 16 deterministic CSVs whose hashes exactly match the prior two scoped O1/O2 builds and individually qualified branches. The integrated tests connect capacity-weighted remap to nonlinear implicit schedule with exact modeled roots, and analytic optical log sensitivity to independent per-layer absorption power balance.

Each replay:
- T15: 158 oblique logarithmic sweeps, including 38 propagating underflows; maximum log T discrepancy 5.789e-11 against independent references.
- T16: 156 thickness derivative cases,15 high-precision derivative controls,16 ordinary-power underflows; maximum log derivative discrepancy2.027e-16, comparison finite difference maximum discrepancy4.515e-6 in these cases. No universal gradient superiority claim.
- T17: 108 nonlinear boxes certified,21 previous failed boxes rescued,99 tighter;52,722 independently replayed exact cuts,13,824 exact corner roots/27,648 fields,1296 dense roots/10,044 fields. Largest initial width154.5293, tightened42.9252; maximum relative width reduction99.7588%, retained conservative enclosures.
- T18: 100 capacity resampling cases,99 qualified/1 explicit range abstention;2,828 destination cells/12,690 exact intersections. Modeled energy defect max1.387e-16 vs unweighted temperature remap max3.789 relative,82 improved cases. Finite constant local capacity only.
- T19: 84 optical sweeps/1484 layer rows,1132 positive/352 zero;13 positive underflows and17 nonpositive ordinary flux-subtraction losses preserved by log integration;7 independent quadratures, max log absorption discrepancy2.701e-11.
- T20: 108 nonlinear schedules/648 implicit steps/5,832 exact original-row signs;324 exact dynamic roots/810 fields,2,916 dense field checks and216 source-free energy checks; max field discrepancy8.882e-16, max enclosure width1.999e-14. Discrete modeled steps only, no continuous-time guarantee from this branch.

These are declared finite numerical model results, not hardware, physical experiments, fabricated-device, clinical, GPU or continuum certification. Raw science hashes correspond to deterministic reference outputs; compact published summary CSVs are normalized to LF line endings. Benchmark performance is host-dependent.

Final full native Release qualification: clean 157 core +432 remaining CMake/Ninja build actions, 222/222 CTest groups (78.70 seconds on this host), including all 995/995 aggregate native tests. Prior Wave2 six-driver numerical gate independently replayed on the same final CMake core and matched all13 original hashes. Prior Wave1 eight-driver replay also matched all21 original published hash values on that final core. Thus all three G6 integration waves retain the independently qualified numerical baselines, as tested. No main branch was changed in this qualification.
