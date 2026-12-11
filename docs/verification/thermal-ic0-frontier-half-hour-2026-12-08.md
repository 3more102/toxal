# Thermal IC(0) frontier half-hour qualification

The optimized IC(0) path (change `aa4d9364dee7d59dd24d70b3e3880a05961785ad`) passed the existing half-hour mode on December 8, 2026. The Linux Release static core and the unchanged witness were built from `d93d1060b8a4279101cfe995b23c105b3c2dda4a`. No remote branch was written.

| Check | Measured result |
| --- | --- |
| Mesh, accepted steps and fields | 20,447,232 tetrahedra; 16 accepted steps and 17 frames |
| Continuous solver clock | 2087.254878123 s, above the 1800 s gate |
| Witness wall clock | 2111.766417219 s; excludes separate restart and rejection checks |
| Full verification envelope | 21:04:50 to 21:47:25 UTC |
| Memory | 5,630,680 KiB peak RSS; 5,756,344 KiB peak virtual under a 6500 MiB virtual cap |
| Maximum independent nodal / wall-energy / balance errors | 4.6700421e-11 K / 4.3697621e-11 J / 3.9297454e-11 J |
| Worst relative CG residual | 9.9031387e-14; median 504 iterations |
| Recovery | Fresh native checkpoint replay reproduced the final two accepted fields and ledger rows byte for byte |
| Negative controls | One-iteration limit and corrupted checkpoint rejected without publishing a failed step |

All 17 frame hashes, the full and restarted ledgers, the checkpoint digest
and final artifact hashes match the earlier 16-step run of the frozen
pre-optimization solver. This qualifies accuracy and restart at frontier
scale for the new implementation. The earlier run needed 2307.468411482 s
on a different host/allocation; these are **not** paired speed measurements.
The controlled 786,432-element performance comparison remains separate.
Neither an optimized hour nor an optimized 30M run is implied by this
qualification. This is the seventh verified half-hour; the five verified
hour passes are unchanged.

The compact evidence is in the private checkpoint; the inventory records
its digests without storing raw thermal checkpoints in version control.
