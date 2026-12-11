# Immutable storage for transient material endpoints

The prepared step cache must remember both endpoint matrices exactly:
conductivity, capacity/mass, and the time-dependent Robin film. Previously
the dynamic state owned the evaluated CSR arrays and the cache deep-copied
the same arrays. Dynamic assembly now publishes a sealed const matrix and
both the material state and endpoint snapshot retain shared ownership.
The cache still takes a private snapshot of borrowed static input, and an
empty matrix and an absent matrix remain distinct. Equal endpoint matrices
can share one slot; different matrices still match only by exact canonical
contents, never by a hash. The right-hand side, boundary loads and
the independent CG/IC(0) key and cache are unchanged. Owners are published
only after successful assembly; the immutable handle must correspond to
the actual endpoint supplied. No public option or solver result layout
changes.

The ownership regression covers wrong-owner rejection without altering the
old key, pair ordering, equal-but-distinct endpoints, holding data after
the producer drops its references, and releasing it on invalidation.
The pre-existing snapshot mutation and failed-rebuild tests still cover
non-owning callers and failure recovery. All 52 CTest groups passed
(487 unit cases).

## Adaptive control

The 24,576-tetrahedron manufactured adaptive case uses
`T(t)=5+t³`, varying capacity and conductivity, and a varying Robin film.
The initial large step must be rejected. A full/half-step run accepted
25 attempts and rejected 2, with a maximum temperature error of
3.27e-5 K and closure of 1.16e-14 J. Both archives produced identical
accepted fields, attempted step history, physical ledger, CG residuals
and cache-build counts (SHA-256
`3ff81590dce030facd69d8346fec1ac2060393793e19700faf6fe5533f616c0c`).
The witness observes only accepted fields and verifies that the rejection
indicator matches the adaptive tolerance.

## Large fixed-step observations

The variable-capacity slab at 10⁸:1 contrast and 9,437,184 elements
produced the same 38,740,248-byte field trace (SHA-256
`607471cb1d91eaaf31ca852a3442482fc4a2c0edbf479ef40277da494fc84323`),
the same physical and linear solver diagnostics, and 762 CG iterations
in both archives. The direct wall exchange error was 1.41e-11 J and
closure was 1.34e-11 J. Peak RSS fell from 4,889,756 to 4,203,404 KiB,
about 670.3 MiB (14.0%) less, and peak virtual space from 5,423,408
to 5,074,808 KiB. Treat the measured solver times as samples, not a
performance claim.

The 4,718,592-element dynamic-capacity/conductivity mixed-film workload
matched bit for bit too (534 total CG iterations) and peak RSS fell
from 2,747,448 to 2,445,808 KiB (294.6 MiB, 11.0%). The invalid
last-conductivity-sample control on the narrower mesh still rejected
the endpoint and emitted only the same two accepted fields.

Build both Release archives first, then set the optional lab controls:

```bash
TOXAL_MIXED_PROFILE=mixed-mega TOXAL_MIXED_VA_CAP_MIB=2910 TOXAL_CHECK_ADAPTIVE=1 \
  verification/experiments/run_main_step_workspace.sh PREVIOUS_CHECKOUT CANDIDATE_CHECKOUT NEW_OUTPUT_DIRECTORY 5100
```

The optional caps are Linux process virtual address-space limits, not RSS.

Under a 5,100 MiB virtual address-space cap, the revised 9.44M build
reproduced the full uncapped trace exactly; the previous build stopped with
`std::bad_alloc` after a valid 25,826,832-byte prefix. Under a 2,910 MiB
cap, the revised mixed run was again exact and the previous build stopped
after a valid 13,046,592-byte prefix. Each failed run published only its
two preceding valid fields, matching the uncapped prefix exactly.
