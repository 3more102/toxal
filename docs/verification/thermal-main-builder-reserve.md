# Exact sparse builder reservation

The streaming sparse builder assembles each row in a small ordered vector,
with a tree fallback for wide rows. During finalization the old
implementation appended into geometrically growing sparse index and value
arrays while some assembly bins remained live. This is separate from
materializing an existing CSR combination, and affects each assembled
thermal mass/stiffness endpoint.

The revised builder counts only entries that survive the configured drop
test, allocates the final payload arrays once, then emits sorted row
entries and frees their temporary bins as before. It does not change
assembly callback ordering, duplicate accumulation, underflow/overflow
handling, sparse layout, matrix order or ABI. The extra scan trades work
for reduced reallocations and retained capacity.

Tests compare small and tree rows against the independent triplet
implementation, including exact-threshold values, full cancellation and
empty rows. Deferred overflow must still be raised.

## Reproduction

Build parent and candidate in Linux Release, then run:

```sh
verification/experiments/run_csr_builder_reserve.sh \
  PARENT_CHECKOUT CANDIDATE_CHECKOUT NEW_OUTPUT_DIRECTORY
```

The standalone witness compiles the builder from each checkout. It
checks the complete canonical matrix using a formula for the expected
column offsets and coefficients and publishes a deterministic 64-bit
content fingerprint. Counts are ordinary scalar allocator requests at
least the size of a complete field vector, during finalization only.
Process high-water RSS includes fixture assembly, which is identical.
These metrics do not establish a timing gain.

The thermal integration witness is
`verification/experiments/run_main_stream_rhs.sh`, comparing against the
parent at 8,000 MiB virtual address space with the candidate separately
capped. This is a Linux process virtual-address limit, not an amount
of resident memory.

## Recorded results

Linux Release, parent `02ded24`, candidate `f8e2574`.
CTest passed 52/52, including 499/499 unit tests.

The standalone 1,310,720-row builder retained 13,516,800 sorted
coefficients in both versions, with fingerprint `96719c6678526103`.
Finalization dropped from 9 large allocations / 513,802,248 cumulative
requested bytes to 3 / 226,754,568 B. Peak RSS in this particular fixture
**increased** from 599,232 to 683,008 KiB, with matching pre-finalization
peaks of 461,568 KiB. Finalization also took 0.90 s vs. 0.57 s in these
single runs. Fewer allocation requests do not guarantee lower RSS or
faster finalization in isolation.

The 15,728,640-tetrahedron variable-capacity simulation matched all
three fields and physical/CG diagnostics exactly. Its 64,300,824-byte
trace SHA-256 is
`71b91ae29f19082fea0b7b95b7b490c9486b81d5fe07fcd999e51345a524c188`.
Virtual peak dropped from 8,127,308 to 6,468,828 KiB (1,619.6 MiB),
and RSS from 6,482,864 to 6,437,504 KiB (44.3 MiB). At a fixed 7,500 MiB
Linux virtual limit the candidate finished, whereas the parent failed
allocation during the second evolved state and emitted only the exact
42,867,216-byte initial/accepted prefix. Both successful runs took
933 linear iterations; maximum analytical temperature error was
6.18e-11 K, independent wall-flux energy error 2.06e-11 J, and
integrated closure 1.09e-11 J. The thermal solve took 323.65 s
(candidate) and 300.65 s (parent) in the comparison, so no speedup is
claimed.

The 4,718,592-tetrahedron mixed-film run matched its full trace/ledger
(hash `1ab29be9c3488e97d5794c0d282d4332b0e7a14ffc58980f0d097564c00517d9`);
peak virtual was 2,218,252 vs. 2,619,868 KiB and RSS was 2,210,476 vs.
2,259,796 KiB. Adaptive 24,576 cells matched with 25 accepted and two
rejected steps. Injecting invalid capacity at sample 3,145,728 on the
resumed 786,432-cell case reproduced the exact initial field, no
evolved field, and no new ledger row.

## 18.87-million-element stress run

Set `TOXAL_BUILDER_CHECK_STRETCH=1` on the standalone reproducer
to also verify the larger transient solve under 8,000 MiB per-process
virtual address space. It uses 128 × 128 × 192 boxes, 18,874,368
tetrahedra and 3,211,713 nodes, 20% more tetrahedra than the 15.73M
test. The candidate completed two evolved states (995 CG iterations)
in 381.01 solver seconds, peaking at 7,572,680 KiB RSS and 7,703,592 KiB
virtual space. The analytical field error was 4.93e-11 K,
independent wall-flux error 1.42e-11 J, and energy closure 2.14e-11 J.
All three fields span 77,081,112 bytes, SHA-256
`3decb482ab1175a9b20fb74a5a9e9810b2ed88722030a2b083331a42a0633b9c`.
This is a two-step stress/capacity check, not an endurance claim.
Under the same limit the parent threw `std::bad_alloc` during the second
step. Its 51,387,408-byte initial/first-evolved prefix matched the
candidate exactly, with SHA-256
`16a31a6959f40c092a54a2dd939f038874172678d3500944468d62115ce21663`.
