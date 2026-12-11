# Native checkpoint replay at 12.58 million tetrahedra

The native v1 reader now reuses a bounded token buffer. Canonical files
remain identical. The reader rejects a token over 128 bytes after
extracting at most 129 bytes of it, rather than materializing the whole
token. It still validates the full contents of a shorter token, including
rejecting an embedded NUL, and rejects nonfinite fields, a mismatched
mesh and extra trailing data. The unit regression accepts a valid
128-byte token and rejects a one-megabyte token without reading its tail.
All 52 CTest groups (489 unit cases) passed.

## File validation

The 12,582,912-element slab has 2,146,689 nodes. Its native v1 checkpoint
was 485,521,225 bytes. Before attempting replay, the original and new
reader both read it with identical time and terminal nodal value under
a 2,100 MiB virtual-address cap. The process needed about 1,209 MiB peak
RSS in each reader-only experiment. The two reads per archive included
mesh validation and covered roughly 8.7–10.6 s; those samples do not
establish an I/O speedup.

Changing one mesh coordinate without changing counts was rejected.
Truncating the file at the tail was rejected before any field or ledger
was emitted. A one-byte edit to a final, finite temperature left native
v1 syntax and mesh checks satisfied but changed the loaded field. A
trusted SHA-256 sidecar independently detected it. This is not a new
integrity field in native v1, and a sidecar is not an authenticity proof
if both the sidecar and the checkpoint can be replaced.

To reproduce the current driver using matched Release archives:

```bash
TOXAL_RESTART_VA_CAP_MIB=5500 verification/experiments/run_main_capacity_soak.sh BUILT_CHECKOUT NEW_OUTPUT_DIRECTORY max
verification/experiments/run_main_checkpoint_limits.sh PREVIOUS_CHECKOUT CANDIDATE_CHECKOUT CHECKPOINT NEW_OUTPUT_DIRECTORY
```

The first command uses one solver archive for both uninterrupted and
restarted runs. In the cross-version experiment below, the uninterrupted
reference used the original archive and later processes linked the new
checkpoint reader ahead of that same solver archive. The solver kernel
and on-disk writer are unchanged. Virtual-address limits are not RSS
limits. These checkpoints store the referenced thermal state from the
manufactured slab; material callbacks, reference conventions and solver
settings must be recreated by the caller.

## Cross-version solve under pressure

The uninterrupted run took four Crank–Nicolson steps from 0.25 to 0.75 s
under a 5,500 MiB virtual-address limit. The checkpoint was saved at 0.50 s.
Maximum nodal error against the analytical field was 8.66e-11 K; direct
wall exchange error was 1.19e-11 J and discrete energy closure was 2.34e-12 J.
The original-reference run used 1,718 CG iterations and about 5,169 MiB
peak RSS. Its 447.38 s solver clock includes checkpoint writing, independent
observers and output, not mesh creation.

With the same cap a fresh process using the bounded parser reproduced
both resumed steps exactly: all 51,520,536 bytes of its three frames
(including the checkpoint frame), plus both physical/CG ledger rows.
Resume time was 208.25 s excluding the read; its SHA-256 was
`cd05ba86a740985908f177f66c391441b1d6c0cc586263073246ad24f2915d60`.
The unchanged checkpoint SHA-256 was
`b1b5674f965a3d5ba9aa377c2990a56269ee619640b5c90ada56a314d41c623c`.
A separate attempt failed closed at capacity sample 50,331,648 out
of 50,331,648, retaining only the single exact initial frame and an
empty ledger.
