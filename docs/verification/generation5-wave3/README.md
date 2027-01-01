# Generation 5 wave 3 integrated research preview

Exact wave 2 parent: `9f77e5fb23a96880e23a0bbf799c09502c47c868`, tree `bff5b331e21aaf8e776139de0bf0b4bfc93b574c`. Default branch unchanged.

Five separately qualified workstreams are combined:

- FVM SDIRK2: explicit native two-stage fixed integration with positive stage-weighted heat ledger. Existing BE/CN APIs unchanged.
- Radiative load continuation: transactional positive thermal solution continuation, preserving rejection/range diagnostics.
- Constructive CSR condition bounds: verified witnesses with explicit abstention.
- Temporal residual audit: January 1 reimplementation, not byte-identical to the interrupted prior work; diagnostic for declared finite linear heat systems, independent of SDIRK2.
- Thermal conductivity parameter box screening: conservative declared finite-model intervals and budgeted refinement, not physical certification.

The two patches to the fixed heat source/header share insertion anchors. Both SDIRK2 and temporal audit declarations and full implementations retained; actual merged function text checked byte-identical to individual feature files. Ordinary fixed solver's opt-in audit hook retained. The five extensions' CMake registrations were combined without replacing pre-existing tests. Thirty nonmerged feature path Git blobs were also checked directly against their individually published public branch trees, with zero mismatches. The three intentionally merged paths (the heat header/source and CMakeLists.txt) are documented separately.

The rapid integrated numerical gate initially passed. Full native Release CMake build then completed 141/141 scoped and 396/396 remaining build actions. Scoped CTest passed 2/2; full CTest passed 218/218 (86.03 s), including 891 aggregate native tests without failures. The independent full Release-core gate also passed. Both gates execute five independent benchmark drivers and reproduce 21 deterministic CSVs across two replays; release and rapid hashes match exactly. Nine focused T14/T16 native unit tests pass. Per replay:
- 54 SDIRK/BE/CN cases and independent dense numerical reference, observed SDIRK convergence approximately second order for smooth fixtures.
- 16 continuation trajectories, 416 accepted states, 425 independent sparse reference solves, explicit limited/rejected trajectories.
- 19 CSR systems, 38 diagnostics; independent high-precision witness verification and honest upper abstentions.
- 120 accepted-step BE/CN audit cases and 1,530 true-load subinterval checks; max endpoint mismatch 1.137e-13 K.
- 24 conductivity box cases, 168 leaves, 4,872 dense reference solves, recorded budget cases.

The full native build, full CTest and repeated independent Release-core gate all passed; compact data herein comes from that same full Release core. No claim is made for untested platforms or physical validation.

Replay: after a Release build, `bash verification/ci/generation5_wave3.sh CHECKOUT BUILD NEW_OUTPUT_DIR`. Scientific CSVs compare twice (timing/cost excluded). Compact CSVs preserve numerical results, normalize CRLF to LF only.

All simulation claims concern declared synthetic numerical models; no hardware, fabrication, continuum error certification or universal speed claim.
