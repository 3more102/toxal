# Generation 7 integrated research qualification

Exact public Generation 6 Wave 3 parent: `bb74594ca6c8ff467e4a8a2f14808dc9abc7be31` / tree `84f0c7c9a42b998b33a78e2b03ec6ae8a1eb77a7`.

All 20 isolated public feature commits were assembled on this exact parent. The clean fresh-applied Release build completed **637/637 actions**, CTest **229/229**, and aggregate unit tests **1079/1079**. Installed SDK tests passed 4/4 existing consumers and one additional external Gen7 graph/optics consumer. The installed runner returned its version.

All 20 independent numerical drivers ran twice against the actual static library built from the clean integrated source. **65 deterministic science artifacts** matched both runs and the individually qualified track datasets byte-for-byte. Timing/cost data were intentionally excluded from deterministic comparison. The original individual scientific limitations and withheld results remain applicable.

| Track | Scope | Qualified public commit |
|---|---|---|
| G7T01 | Oblique optical layer absorption | `450ec8f2bd0ada89e92edb21f79a07bd5a0fe9ce` |
| G7T02 | P1 discrepancy and energy norms | `aba68f84647410debaf254660efa4e052b6076a9` |
| G7T03 | Oblique optical log sensitivities | `8d43f1a6553e469ba592fbf160cbf7e7f2fbebfb` |
| G7T04 | Interval nonlinear graph schedule | `d9df8dcbd6b55ba02bd3d4466cda38c698e721a1` |
| G7T05 | Capacity projection error | `6c83b8205f34fc388b30721ddb03ad49fc7b1292` |
| G7T06 | Optical frequency/material log sensitivity | `64e9ed4a65ccab759fad8a8578c25e577082dc83` |
| G7T07 | Passive graph gradient box | `3fca7f0f6cc4f507cb06c1ec23186745f4fd8530` |
| G7T08 | Weighted cell transfer operator | `b41e9cd5e51966baea56c4cf227946b62540915a` |
| G7T09 | RT1 constitutive gap | `7263d062f6d16fb8d5a5ef53a0c94cb2c5e57de8` |
| G7T10 | Coherent optical absorption | `656fb0e91626559b2199b192b448b75d81d11304` |
| G7T11 | Nonlinear graph time residual | `d109ec2f4d9b283db53fe325d097431940d23671` |
| G7T12 | Graph slow relaxation rate | `073712df92dfe197093c9de1df3924e725d387a5` |
| G7T13 | Affine tensor residual | `ef8c5a758440118dcca2266389661e22a20b88e1` |
| G7T14 | Complex Bloch logarithmic response | `d44bc83fc2f3be53eef17d7fb9920466bbea7668` |
| G7T15 | Affine residual envelope | `fd20e588c065bb4a9d4edfdd9443a2435936c09a` |
| G7T16 | Ordered graph spectrum | `4df9a551e05943d3fd47c47ff27feeb140792439` |
| G7T17 | Incoherent optical transport | `c47840cefcbd7caa59c78c60ca4ce03399e5ab8c` |
| G7T18 | Affine Robin face operator | `3021cc33df11022c67dd56206a267809451baad6` |
| G7T19 | Harmonic graph response | `cbf8634830b33094e348df8a4f3909da305e7706` |
| G7T20 | Repeated coherent stack logarithmic response | `e7732904cc5c055e8110193c9b6d71c9b3c23d4f` |

## Reproduction

```sh
python -m pip install --requirement verification/ci/generation7_requirements.txt
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
bash verification/ci/generation7_scientific_gate.sh . build/libtoxal_core.a /new/output/path
python verification/ci/generation7_scientific_compare.py verification/ci/generation7_expected_science.json /new/output/path
```

A manually dispatchable owner-review GitHub Actions workflow is included; it has not been executed or claimed successful by this local qualification. The independent scripts use the pinned Python dependencies (NumPy 2.3.5, SciPy 1.17.0, mpmath 1.3.0). Qualification used Python 3.12.16 and GNU C++ 14.2.0. The static-library path above is for the tested Linux build; exact CSV equality is not a claim about all platforms. Individual numerical methods preserve their explicitly declared finite-model assumptions, range checks, abstentions and verification scopes. These software results do not establish fabricated-device performance, physical validation, continuum correctness beyond the declared mathematical certificates, safety certification or production readiness. The main branch is not changed by the review integration.
