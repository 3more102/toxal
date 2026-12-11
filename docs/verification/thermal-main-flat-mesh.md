# Flat face validation for the 3D thermal path

The previous tetrahedral validator allocated a tree node for each
canonical tetrahedron and unique face. This batch replaces the two
trees with sequential flat stages. It sorts canonical four-vertex
keys to detect duplicates, releases that storage, then sorts face
records by canonical triangle and original face ordinal. A record
contains three vertex IDs and one packed ordinal/winding word
(16 bytes on the compact path). It switches to native-width IDs when
compact indices or ordinals cannot represent the mesh.

The geometry, range, repeated-index, duplicate, manifold, same-side
and unused-vertex checks remain. The face pass keeps the encounter
order when more than one face is invalid. Geometry and topology are
now separate stages, so the first diagnostic can differ for a mesh
with multiple independent classes of invalidity. Public signatures
are unchanged. Extraction retains both the original lexicographic
face-key order and the exact outward vertex tuples; validation alone
does not allocate a returned boundary list.

## Reproduction

Build Release archives from `7802b2c` and the current candidate.
Reuse a 4,718,592-tetrahedron v1 file from the
[native checkpoint witness](thermal-main-mega-restart.md), then run:

```sh
verification/experiments/run_main_flat_mesh.sh \
    "$PREVIOUS" "$CANDIDATE" "$CHECKPOINT" /tmp/thermal-flat-mesh
```

Both comparison binaries use the previous public headers. Two
independent runs per build extract the 114,688 outward triangles
and validate the whole mesh, then reload and re-emit the same
173,678,573-byte checkpoint. The separate 800 MiB cap is applied to
virtual address space for the complete checkpoint rewrite process,
including mesh creation, validation, load and write. The case does
not assert that the full thermal solve fits under that cap.

One uncapped mixed-material solve per build checks the unchanged
analytical gates. The ordered boundary, output checkpoint and
full solve/energy/iteration trace are all compared byte for byte.
A coordinate change with the same number of nodes and elements
must still fail before a thermal trace is created.

## Verified results

Linux x86-64, GCC 14.2. All 52 CTest entries passed (479 unit cases).
The ordered boundary and checkpoints matched in both repeats.
The peak and timing rows are medians of two fresh process launches
per implementation. The full solve comparison uses one pair.

| Measured phase | Previous | Flat | Detail |
| --- | ---: | ---: | --- |
| Mesh creation and validation peak RSS | 1,396.7 MiB | 455.3 MiB | (67.4% reduction) |
| Build with outward extraction | 10.05 s | 3.21 s | time |
| Separate validation | 5.86 s | 3.24 s | time |
| Checkpoint rewrite process peak RSS | 1,402.6 MiB | 461.5 MiB | (67.1% reduction) |
| Checkpoint read and validation | 6.08 s | 3.82 s | time |
| Checkpoint write and validation | 6.55 s | 4.77 s | time |
| Full solve peak RSS | 2,935.9 MiB | 2,907.7 MiB | Whole process |
| Full thermo solve | 67.53 s | 62.04 s | time |

The ordered boundary trace is **2,752,512 bytes**
(SHA-256 `58a86caf010834a7896195ce68c1d6395e950b8e7e26764d1a0b07a2374c8355`). The full solve trace is **19,570,032 bytes**
(SHA-256 `1ab29be9c3488e97d5794c0d282d4332b0e7a14ffc58980f0d097564c00517d9`). Both matched bit for bit. Maximum field error was
`7.62e-10` K; signed reaction error
was `4.45e-07` J.

Under the 800 MiB virtual budget the full checkpoint rewrite
produced the same **173,678,573-byte** file
(SHA-256 `420362a8bfd25f542b33536feecadcebbed10c002388cbe065db09bc31183cc7`). The previous process threw
`std::bad_alloc` under that limit. Both builds rejected the
same-count geometry change before opening a thermal trace.

[Topology measurements](thermal-main-flat-mesh-topology.csv) ·
[Checkpoint measurements](thermal-main-flat-mesh-checkpoint.csv) ·
[Thermal solver measurements](thermal-main-flat-mesh-solve.csv).

Replacing the last of 4,718,592 tetrahedra by a vertex permutation
of the first also returned the duplicate-cell diagnostic in both
builds without opening a boundary trace.
