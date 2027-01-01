# Generation6 Wave2 integrated qualification

Public exact parent Wave1 commit `073f1e65342ad0d645b0e9dac2bdba5f74cce1b3`, tree `9761f395fd8506744f7284eee083af951ae87a26`. Parent tree reconstructed by selective exact G5+Wave1 paths. All 1770 unchanged tracked files, modes, and 42 independently published feature blobs matched. T09–T14 are included with additive CMake registration; two integrated cross-module tests are added. Earlier sources and numerical baselines are preserved.

Reproduce clean native full qualification:

```bash
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
ctest --test-dir build --output-on-failure -j3
bash verification/ci/generation6_wave2_full_core.sh . build/libtoxal_core.a wave2-evidence 2 O2
cmp wave2-evidence/SHA256SUMS verification/ci/generation6_wave2_expected.sha256
```

The six-driver gate links the actual CMake-built core. It passed 119 focused native tests and six independent optics suites including 6681 batch checks; both actual full-core replays of all 13 scientific CSV files were byte identical and equal to the O1/O2 scoped baselines and individually qualified branches. A prior Wave1 eight-driver gate rerun against the same new CMake-built core independently verified all 21 original published Wave1 science hashes, not just internal consistency. Cross tests exercise identification→bounded parameters→nonlinear enclosure with independent known root; and Kron reduction→CSR Schur certificate with exact known directional quadratic form.

Per full-core replay:
- T09: 144 inverse runs/rank proofs, 477 exact parameter comparisons (zero discrepancy on manufactured dyadic data), 477 independent SVD/least squares checks (max9.55e-15). Inconsistent, rank-unproven and nonpassive cases withheld.
- T10: 72 bounded inverse cases, 12,264 exact cut proofs, 18 exact infeasibilities, 54 enclosures including 18 budget-limited, 792 independent LP extrema with zero outside. A surviving enclosure does not assert existence without witness.
- T11: 135 Schur sweeps, 288 exact PSD checks, 1,620 directions and 630 exact rational solves; insufficient witnesses abstained.
- T12: 144 nonlinear cases, 2,304 exact row signs, 72 exact nonlinear roots and 288 fields, 1,152 dense reference fields with max field discrepancy5.69e-14.
- T13: 122 native normal optical logarithmic sweeps, 22 underflows retained finite logT; max log discrepancy1.56e-11, phase1.20e-13. Declared passive scalar optics only.
- T14: 108 nonlinear parameter boxes (87 certified,21 withheld), 1,230 exact row signs, 13,824 exact corner roots/27,648 fields, 1,044 dense roots/7,380 fields with zero outside. Largest certified width154.53 vs largest sampled range0.9733 demonstrates conservatism. No universal precision or physical claim.

Numerical finite models and synthetic fixtures only. No silicon, hardware, experimental measurements, clinical, fabrication, GPU, or continuum-model certification. Host-dependent timing is not a universal speedup. The deterministic hash manifest refers to original generated raw/reference CSVs.

Final full native Release qualification: clean 151 core +422 remaining CMake/Ninja build actions; 219/219 CTest groups (155.16 seconds on this host), including 979/979 aggregate native tests. All tests passed. The selected published CSV summaries use normalized LF line endings for repository hygiene; original scientific hash manifests still refer to raw outputs.
