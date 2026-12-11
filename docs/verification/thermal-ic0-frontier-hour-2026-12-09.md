# Optimized thermal frontier: full-hour qualification

On December 9, 2026, the Linux Release static core from
`70cb1a6da69074feb92bdfd83ac9ca945808be72` passed the 3,600-second
continuous-solver gate as well as the separate restart and rejection checks.
This is the first full-hour qualification of the optimized IC(0) path
(`aa4d9364dee7d59dd24d70b3e3880a05961785ad`), not an extra half-hour run.

| Check | Result |
| --- | --- |
| Mesh | 20,447,232 linear tetrahedra; 3,477,969 nodes; 3,451,008 free temperature DOFs (one prescribed face) |
| Progress | 34 accepted steps, 35 frame hashes; prescribed material contrast 1e8 |
| Solver continuity | 4,059.765260276 s in one solve; 4,087.207026225 s witness wall time |
| Full verification envelope | 00:36:24 to 01:51:25 UTC; includes a fresh restart and both negatives |
| Memory | 5,603,700 KiB peak RSS; 5,729,180 KiB peak virtual, under the 6,500 MiB virtual cap |
| Maximum independent errors | 6.8290262e-11 K temperature, 7.0203212e-11 J wall energy, 6.2770233e-11 J energy balance |
| Native v2 checkpoint | Fresh restart at step 32 reproduced the last two steps and ledger rows byte for byte |
| Negative controls | A forced one-iteration limit and a corrupted CRC-64 were rejected without accepting a failed step |

All 35 frame digests, full and restart ledgers, and all seven artifact hashes
match the previous 34-step frozen reference. The first 17 frame hashes also
match the independently qualified optimized half-hour run. The optimized and
frozen hour timings are from different host allocations; this is a numerical
equivalence check, **not** a speed comparison. The controlled IC(0) benchmark
is documented separately. This qualification does not cover 30M-element
endurance, Windows, other physics, or commercial-product performance.

## Reproduction

Build the Release `toxal_core` static target on Linux (this run used
GCC 14.2 and an Intel Xeon Platinum 8573C). From the checkout:

```bash
TOXAL_M1_CORE_ARCHIVE=/absolute/build/libtoxal_core.a \
TOXAL_M1_DURABLE_DIR=/absolute/new-compact-proof-directory \
TOXAL_M1_TRACE=bounded TOXAL_M1_EARLY_RELEASE=1 \
TOXAL_M1_VA_CAP_MIB=6500 TOXAL_M1_MODE=full TOXAL_M1_FULL_STEPS=34 \
bash verification/experiments/run_thermal_m1_endurance.sh \
     "$PWD" /absolute/new-raw-run-directory
```

The script's required scratch space was 1,174 MiB. This run supervised one
witness at a time. Its duration is measured, never inferred from wall-time
pauses or aggregated across runs. The compact audit and file hashes are in
the private checkpoint. Raw simulations are not in version control. Total
verified duration inventory is now 6 full hours and 7 half-hour runs;
interrupted prefixes remain excluded.
