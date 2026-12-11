# Retire a proven-stale thermal step operator before assembly

An operator slot caches the exact previous and next material/film
endpoints used to build the last transient step. If the solver advances
from `(A, B)` to `(B, C)`, and the last slot owned two distinct matrices
`A != B`, the old previous-side key cannot match. Waiting until after
assembling `C` can pin all three material generations at peak memory.

Before assembling the requested next material, retire the operator slot
if any already-known key makes a cache hit impossible. The existing full
check still handles equal and coalesced keys, omitted film, and the
not-yet-assembled next material. Shared matrix lifetime lets the previous
state keep its own endpoint after retirement. The independent IC(0)
cache remains intact, so reuse and its exact-matrix counter are unchanged.
No changes to material callbacks, sparse math, precision, public options,
or accepted-step ordering. On an internal failed rebuild a proven-stale
operator slot can now become empty earlier; a failed step is still not
published.

The focused unit runs changing and time-constant capacity. A callback
at the later endpoint verifies the stale slot has already been released,
the equal-value slot has not been released, and the prior IC(0) factor
is still present. Callback sequence/count and final temperature are
checked independently; the changed case rebuilds twice and the unchanged
case once.

## Reproduction

Build parent and candidate in Linux Release, then run:

```sh
verification/experiments/run_early_retire_3d.sh \
  PARENT_CHECKOUT CANDIDATE_CHECKOUT NEW_OUTPUT_DIRECTORY LINUX_VA_CAP_MIB
```

The witness checks 18,874,368 tetrahedra with variable heat capacity
and a conductivity ratio of 10^8, against the previous implementation's
8,000 MiB reference. It compares all three temperature fields and all
physical/CG summary columns. A separate old run at the same requested
limit verifies any accepted prefix before allocation failure. The
limit is virtual address space, not RAM.

For a time-history check without creating a checkpoint, compile
`verify_main_dynamic_capacity_3d.cpp` against each intended library
and run `100000000 moving max OUT.trace 4 --ledger OUT.ledger`. The
ledger includes the energy and CG row for each evolved state. Set
`TOXAL_CAPACITY_MEMORY_CSV=OUT.mem.csv` to record Linux resident memory and
virtual address space at the first quadrature sample of each distinct
capacity-evaluation time. These are live, stage-specific samples rather
than process peaks.

## Recorded results

Linux Release parent `afafcdd`, implementation `39044c0`.
CTest passed 52/52 groups and 500/500 unit cases.

On 18,874,368 tetrahedra, both builds under an 8,000 MiB virtual
limit took 995 CG iterations and produced exactly the same
77,081,112 bytes of fields and physical/CG summary. The trace
SHA-256 is `3decb482ab1175a9b20fb74a5a9e9810b2ed88722030a2b083331a42a0633b9c`.
Maximum analytical temperature error was 4.93e-11 K, independent
wall flux 1.42e-11 J, and energy closure 2.14e-11 J.
Peak RSS fell from 7,572,680 to 7,456,844 KiB (113.1 MiB), and
peak virtual space from 7,703,592 to 7,587,856 KiB (113.0 MiB).
Solver time was 381.01 vs. 380.74 s in single runs; no timing gain
is established. A candidate run at 7,200 MiB still rejected the
second step with an allocation failure; the prior 51,387,408 bytes
matched the successful trace. No lower successful cap was tested on
the 18.87M mesh.

The 4,718,592-cell case with simultaneous dynamic capacity, conductivity
and film matched the complete field and CG/energy ledger (hash
`1ab29be9c3488e97d5794c0d282d4332b0e7a14ffc58980f0d097564c00517d9`).
Peak RSS fell from 2,210,476 to 1,907,400 KiB and virtual from
2,218,252 to 1,914,812 KiB, a reduction of about 296 MiB each.
The adaptive 24,576-cell case matched all 25 accepted and two rejected
steps, including operator/factor build counters (hash
`3ff81590dce030facd69d8346fec1ac2060393793e19700faf6fe5533f616c0c`).
Invalid capacity at quadrature sample 3,145,728 of the resumed
786,432-cell test left the same initial field and empty energy ledger
on both builds.

A four-step rolling run on 12,582,912 tetrahedra completed under
a 5,200 MiB virtual-address limit in 426.10 solver seconds. Its five
fields (85,867,560 bytes) and four energy/CG ledger rows were exact
matches to the earlier checkpoint/rolling reference. Trace SHA-256:
`9a60fb91f51bc1b42289550dd60652051e7e73eb70c3abc0723956822f5cac29`;
ledger SHA-256:
`7807ed0f7a282b35455449b2d88fe35220bd9923f624e9bd3f92c2e94519b5de`.
Peak RSS was 5,205,680 KiB and virtual peak was 5,260,820 KiB.
The 1,718 iterations, 8.66e-11 K field error and 2.34e-12 J
balance error matched the reference exactly.

A separately instrumented four-step, 786,432-tetrahedron comparison
also matched the field and ledger bytes. At the first capacity
quadrature sample of the three post-retirement periods, reported
resident memory (KiB) was:

| Time | Parent | Candidate |
| ---: | ---: | ---: |
| 0.500 | 271,596 | 224,164 |
| 0.625 | 311,672 | 239,336 |
| 0.750 | 327,484 | 302,128 |

These live samples isolate the assembly window; they are not process
peaks. The field trace hash is
`777ef6b98f389ebc3f4b0c80f04f561b7d62be9564759bcecde3978cc894e688`.

Set `TOXAL_EARLY_RETIRE_CHECK_MIXED=1` on the reproducer to also run the
mixed film/material case with a 2,000 MiB virtual cap. At that cap
the candidate completed both evolved steps and matched the complete
19,570,032-byte reference trace, including the final energy/CG ledger.
The parent threw `std::bad_alloc` on the second step; its initial
and first-evolved frames (13,046,592 bytes) matched the accepted prefix.
