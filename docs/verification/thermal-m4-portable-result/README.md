# Portable result gate: native Toxal controls

Release Linux GCC 14.2, Xeon Platinum 8573C pinned CPU 8, 1,200 MiB
virtual cap. The separate Python checker reproduced all three report
files byte for byte from the exported solver results. IDs and row/cell
vertex order in each output packet differ from the original solver
ordering. Five-run baseline timing is documented separately; these
are untimed acceptance receipts, not performance measurements.

| Tetrahedra | Free temperatures | Nodal maximum (K) | Peak heat-history error (J) | Peak first-law residual (J) |
|---:|---:|---:|---:|---:|
| 3,072 | 567 | 0.3745775 | 0.5116096 | 4.110e-13 |
| 24,576 | 4,335 | 0.1020345 | 0.1205155 | 2.005e-12 |
| 196,608 | 33,759 | 0.0293280 | 0.0355918 | 2.103e-12 |

Each packet validates the full mesh, six boundary groups, every final
temperature and the sixteen-step heat ledger. The 196,608-tetrahedron
case independently reconstructs 802.700356386965 J final P1 heat content
and admits 100 J generation, −47.299643613016 J inward wall exchange.
The `runtime_verified=false` field is deliberate: these receipts validate
numerical result packets only, not solver identity, configuration or runtime.

All 656 Linux Release unit tests and 104 CTest groups passed, including
the new actual native solve and seven corrupted-output controls. The three
existing independent transient benchmark Python tests also passed. The
standalone checker was exercised with Python's Linux-only `resource`
module unavailable. No native Windows or vendor solver run is claimed.
Instructions: [shared benchmark](../thermal-m4-common-benchmark.md#portable-result-acceptance-gate).

## Bounded-memory verifier

The auditor identifies a tetrahedron by its lowest structured-grid node
and its sorted local offsets. The origin must be a valid brick, so a
connectivity that merely wraps across a grid row or plane is rejected.
The six expected offsets correspond to six distinct bits per brick.
Duplicate bits or a count below the full 6*n^3 set fail. Boundary
faces are generated only from the exterior squares; the analytical
temperature is evaluated once per x coordinate but still checked at
every node. The P1 energy integral still streams every tetrahedron in
the original reference order. None of these changes relaxes tolerances.

Reproduce the measurements with a Release build of the native runner.
Generate one packet for each of `--size 8`, `32`, and `48` using the
[native control utility](../thermal-m4-common-benchmark.md#portable-result-acceptance-gate).
Invoke the before and after verifiers four times each as fresh processes
in AB/BA/AB/BA order with CPU affinity 8 and a 1,200 MiB address-space cap.
Use a monotonic clock for elapsed time and Linux `wait4` for child peak
RSS. Compare the JSON receipts byte-for-byte. For the 128 MiB control,
use the same largest packet and change only `ulimit -v` to 131072. This
128 MiB limit applies to the checker alone, not native packet generation.
[Per-run measurements and receipts](compact-metrics.json).

Linux x86-64 (kernel 6.18.64, Xeon Platinum 8573C, Python 3.12.16;
native packet generator GCC 14.2 Release):

| Tetrahedra | Median elapsed before → after (s) | Median peak RSS before → after (KiB) |
|---:|---:|---:|
| 3,072 | 0.122 → 0.085 | 14,592 → 14,080 |
| 196,608 | 4.023 → 1.299 | 72,524 → 24,500 |
| 663,552 | 13.806 → 4.307 | 229,314 → 48,826 |

All 24 timed receipts matched their full reference receipt. At 663,552
tetrahedra, the new checker used 78.7% less peak RSS and completed under
the 128 MiB cap. The old checker failed with `MemoryError` under that
cap and emitted no receipt. The largest packet contained 112,847
reference free temperatures, had 0.0158412 K maximum nodal error,
0.0405856 J maximum heat-history error and 2.64322e-12 J maximum
per-step closure error. The fixed time grid was unchanged. There were
656 passing Release unit tests, 104 passing CTest groups (including the
12 checker tests), and three independent transient benchmark tests.
These are checker performance results, not solver speedups, endurance,
a Windows certification, or a comparison against another solver.
