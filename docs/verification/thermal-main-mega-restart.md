# Native 4.72-million-cell checkpoint replay and streaming

This batch preserves the public checkpoint signatures and text version 1.
The writer still validates the complete mesh, time and field before
emitting any byte. Instead of building an entire serialization in an
`ostringstream` and then copying its string into the destination, it
emits the same canonical tokens through a formatting-isolated
**64 KiB** stream buffer. The destination's width, fill, flags and locale remain
untouched. A short write marks the caller's stream bad and reports
failure. Stream writes are not a file-level transaction; the witness
closes a separate staging file before renaming it into place.

## Reproduction

Build the previous solver (`129b0df`) and the candidate Release archive
on Linux x86-64. Invoke the independent-process test:

```sh
verification/experiments/run_main_thermal_mega_restart.sh \
    "$PREVIOUS" "$CANDIDATE" /tmp/thermal-mega-restart
```

The witness uses the public 4,718,592-tetrahedron mixed-film model with
time-dependent capacity and conductivity at 10,000:1 contrast.
The known configuration and deterministic material and boundary
callbacks are rebuilt by each process. The file itself stores absolute
nodal temperatures, physical time, and exact ordered geometry; it
does not store callbacks, controller state, or solver caches.

The continuous run uses two CN steps from 0.25 to 0.5 s. A separate
process solves to 0.375 s, writes the native checkpoint, and exits.
A fresh process reads it and solves the remaining step. The two split
records must match the corresponding continuous fields, energy ledger
and CG diagnostics byte for byte. Independent analytical gates are
enforced in all three processes.

The rewrite benchmark reads the actual saved field and writes identical
output with each writer (two sequential measurements per build, reversed
order on the second pair). A sink probe samples current RSS when the
first bytes reach the destination and tracks the largest requested write.
The separate peak RSS includes mesh creation and validation as well as
serialization; first-write RSS is not the peak.

Negative cases exercise a truncated footer, trailing data, a nonfinite
temperature, same-count altered geometry and same-count reordered
connectivity. No invalid resume may create a trace. A final finite
digit edit exposes a format limit: v1 has no intrinsic checksum, so it
can parse altered but valid temperatures. A separate trusted SHA-256
digest is required to detect that edit.

## Verified results

Linux x86-64, GCC 14.2: all 52 CTest entries passed (477 unit cases).
The native checkpoint is **173,678,573 bytes** for **815,409 nodes**
at 0.375 s. Its SHA-256 is
`420362a8bfd25f542b33536feecadcebbed10c002388cbe065db09bc31183cc7`.
All four independent rewrites produced exactly the same bytes.

The fresh process reproduced the **13,046,664-byte**
two-field and final-step diagnostic suffix exactly. The maximum
resumed field error was `7.62e-10` K;
the signed reaction error was `4.45e-07` J.
The two split runs reproduced the whole uninterrupted trace
(SHA-256 `1ab29be9c3488e97d5794c0d282d4332b0e7a14ffc58980f0d097564c00517d9`).

| Isolated rewrite measurement | Staged writer | Streaming writer |
| --- | ---: | ---: |
| Largest destination request | 173,678,573 bytes | 65,536 bytes |
| RSS at first write | 1,402.9 MiB | 1,402.9 MiB |
| Whole-process peak RSS | 1,402.7 MiB | 1,402.9 MiB |
| Write duration, including mesh validation and close | 6.14 s | 6.03 s |

Values are medians of two trials per writer.
The whole-process peak also includes mesh creation and reading;
it was effectively unchanged. The benefit measured here is eliminating
the full-size write buffer, not a reduction in end-to-end peak RSS.

All five invalid inputs were rejected before any solver trace was opened.
The syntactically valid edit changed the final stored temperature
from 295.250000 to 495.250000 K: the native
reader accepted it, but the original SHA-256 failed to match.

[Write measurements](thermal-main-mega-restart-writer.csv) ·
[Exact solve trace hashes](thermal-main-mega-restart-solves.csv) ·
[Input rejection controls](thermal-main-mega-restart-rejected.csv).

The [flat mesh-validation follow-up](thermal-main-flat-mesh.md) targets
the peak that this writer change did not reduce. It preserves the same
checkpoint bytes while reducing the rewrite process's measured peak.
