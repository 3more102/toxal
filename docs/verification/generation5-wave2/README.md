# Generation 5 wave 2 integrated numerical research preview

This branch combines four individually verified changes (T08–T11) on the
Generation 5 wave 1 integration. The original default branch is preserved.

- T08: native nonlinear radiative and convective steady heat boundary,
  with finite cell-to-face resistance and independent nonlinear solutions.
- T09: local higher-order RT1 flux reconstruction from declared shared P1
  normal trace moments and affine element sources.
- T10: cellwise SPD tensor matrix-free diffusion with wide contractions,
  including mixed-contrast cancellation and representability controls.
- T11: opt-in exact fused residual and bounded CG refinement with
  explicit stagnation, failure and nonconvergence.

Two actual science runs of the integrated core on 2026-12-31 were preserved
before the temporary build directory was lost. All 27 deterministic raw
scientific CSVs match their recorded SHA-256 values and are byte-identical
between both runs. The complete recorded raw-file hash manifest is included as
`science-20261231.sha256`; it is relative to the replay output directory.
Timings are not compared. The compact independent-reference
CSVs in this directory have only line ending normalization. The exact source
of each individual change was reconstructed against the published commits
on 2027-01-01, with every changed non-CMake blob independently hash-matched.
The integrated CMake target registration is additive. The reconstructed native
Release build completed all 522 build actions on 2027-01-01 with default
examples and tests enabled. CTest passed 216/216 (142.17 seconds), including
875/875 aggregate unit cases, and the four-driver scientific gate
completed twice again. All 27 new deterministic SHA-256 entries match the
archived 2026-12-31 manifest byte-for-byte.

Selected archived independent-reference outcomes (one replay):

| Track | Cases/checks | Observed discrepancy or condition |
| --- | ---: | --- |
| T08 radiative heat | 23 | maximum field difference 1.022e-7 K |
| T09 RT1 | 12 | maximum direct field difference 2.487e-14 |
| T10 tensor matrix-free | 24 solve rows | maximum relative solution error 5.649e-11 |
| T11 fused residual | 32 solver rows | four legacy claims failed the exact residual gate |

The numerical discrepancies and solver statuses above refer solely to the
archived declared finite test cases.

Reproduce the integrated science gate after a successful Release build:

```sh
bash verification/ci/generation5_wave2.sh CHECKOUT BUILD NEW_OUTPUT
```

The seven-track wave 1 scientific gate remains separately available. All
results refer to declared synthetic finite numerical models, not physical
device validation, fabrication certification, GPU speed, or unrestricted
continuum guarantees.
