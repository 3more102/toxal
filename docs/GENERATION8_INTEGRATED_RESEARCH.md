# Generation 8 integrated research qualification

Exact public Generation 7 parent commit `9a5b50fd76146cf6f184aa029321e94e84551c40`, tree `84507c766a8168f7bf6f278cf354e593796ac325`. The tested source tree before adding this documentation and reproducibility package is `1807a0d4b62e58b5081539165fab98e39659169d`.

All 20 individually qualified public features were assembled with verified ancestry and 219 fresh public blob receipts, 198 unique changed paths and exact preservation of 2051 tracked parent-file identities except the specified feature paths. Core feature files remain the exact individually qualified bytes except additive CMake and the explicitly merged T12/T15 mesh-refinement files. Both individual overlapping patches reverse-check against the merge.

One clean Release build directory was configured from the exact source. Compilation was interrupted and resumed in the same clean build directory; the continuation completed all remaining 321/321 actions. Full CTest passed **237/237**, including **1151/1151** aggregate native unit tests. Installed SDK existing consumers passed 4/4 and a new graph/laminate/Dörfler consumer passed 1/1.

All 20 actual numerical drivers ran twice against the built static library. The independent oracles passed 40/40 driver runs and **75 deterministic CSV files** are byte-identical in both actual integrated replays and the original qualified reference datasets. Runtime/host-dependent benchmark data are excluded from these equality claims.

32 actual integrated indicator/refinement/transfer cases; 641 exact rational indicator and prefix observations; 1523 independent map components; 32 load conservation and virtual work identities; native subnormal constant controls every case. Both cross runs are byte-identical.

| Track | Scope | Exact qualified public commit |
|---|---|---|
| G8T01 | Stationary Robin degree-four quadrature | `ffca41bae0c2dfb6587005743bd75fdb7666d25d` |
| G8T02 | Certified affine enclosure | `d53c86c19fc3c38ad08b12008a166e3369d29d50` |
| G8T03 | Uniaxial log-domain optical stack | `b65e952e7478fd0fbac253e53f3d22109930a443` |
| G8T04 | Continuous harmonic band enclosure | `9dc9d518d5913fcf1cf5b51930f076e180a67f29` |
| G8T05 | Graded optical stack CF4 | `6e8b9da7b236de5be67fedd966fa168557fa0d20` |
| G8T06 | Adjoint harmonic goal enclosure | `8105c5332391934732fe8d5f5b061268c8825107` |
| G8T07 | Quadratic P2-P1 defect | `b328973d4ac8312c6230e2bdf6e8d83d4b73d8ad` |
| G8T08 | Diffuse angular transport | `b1834e2aaf2f306bd5f3686ed6b8a9bf3ba0bfaf` |
| G8T09 | Certified nonlinear time residual | `8c75e8c7572fb06fd4216d23c31ecd868e3cdace` |
| G8T10 | Exact P1 gradient and mean flux | `31bcea86472176d3cb238e3fa1e1960c35e39a64` |
| G8T11 | Conductive optical sheet stack | `32ab33f3ebe32c9ec946cca946766f7a08746e43` |
| G8T12 | Exact Dörfler marking | `e1ac94975fcff8f280415657ec28db785f8bb476` |
| G8T13 | Nonlinear source response | `b46ef7a36ad8c3593f7315dbdd829058ab49cf7e` |
| G8T14 | Circular optical polarization | `1a0d12bcde8ba2c42df02ad86ac4af854db15266` |
| G8T15 | Refined P1 primal and dual transfer | `f2c15143453ed694d02097b4837584e7e760b6fa` |
| G8T16 | Rotated birefringent optical stack | `b6e56ea05428b8b69dc029b1d7414cac47cda58e` |
| G8T17 | Primal-dual energy gap | `3d5d757a7abc80370c0ab7ac1e2ded3fc04ee489` |
| G8T18 | Transient cell affine capacity | `478223c27c7b1354867ea85460ad8af83b9ce313` |
| G8T19 | Optical spectral-band integration | `a3264b050c2de0f0b82795840371a5015e7b4a61` |
| G8T20 | Anisotropic static laminate | `f4fc63101b7a805a65872199b13972280f06a7f5` |

## Reproduction

```sh
python -m pip install --requirement verification/ci/generation8_requirements.txt
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 2
ctest --test-dir build --output-on-failure -j 2
cmake --install build --prefix "$PWD/sdk"
cmake -S tests/package_consumer -B sdk-existing -G Ninja -DCMAKE_PREFIX_PATH="$PWD/sdk"
cmake --build sdk-existing && ctest --test-dir sdk-existing --output-on-failure
cmake -S verification/ci/generation8_sdk_consumer -B sdk-g8 -G Ninja -DCMAKE_PREFIX_PATH="$PWD/sdk"
cmake --build sdk-g8 && ctest --test-dir sdk-g8 --output-on-failure
bash verification/ci/generation8_scientific_gate.sh . build/libtoxal_core.a /new/evidence/path
python verification/ci/generation8_scientific_compare.py /new/evidence/path verification/ci/generation8_expected_science.json
c++ -std=c++20 -O2 -ffp-contract=off -Iinclude verification/ci/generation8_cross.cpp build/libtoxal_core.a -pthread -o cross-driver
./cross-driver > cross.csv
python verification/ci/generation8_cross_oracle.py cross.csv
```

Tested using Linux GNU C++ 14.2.0, CMake 4.5.2, Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0. A manually dispatchable GitHub Actions workflow is supplied; no hosted result is implied. Byte equality is for the tested toolchain, not a promise on every system. The individual numerical limits, finite-model assumptions and withheld statuses remain applicable. No fabrication, hardware/laboratory, clinical, physical-device, general continuum or production-readiness guarantee is established. Main branch is not modified by this integration.
