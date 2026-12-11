# 4.72-million tetrahedron thermal stress test

This evidence-only batch compares the material-endpoint optimization
(`129b0df`) with its preceding direct-projection build (`113ad4d`).
No library source, tolerance, solver algorithm, or output format changes
are part of the scale witness.

The new `mega` / `mixed-mega` profiles mesh the same
1 × 0.5 × 0.25 m slab with 128 × 128 × 48 brick subdivisions
and six tetrahedra per brick. The previous 2.36M witness used
128 × 96 × 32. This doubles the element count while refining the
transverse directions; it is not evidence of a universal scaling law.

Both profiles solve two Crank–Nicolson steps with the original
10,000:1 material contrast, prescribed temperature on the left,
and mixed fixed and time-dependent convection on the right. One
problem uses static capacity and conductivity. The other varies
both. Each uses its own analytical temperature, storage, source,
film and boundary-reaction oracles, with unchanged physical gates
and CG stopping rules. Each foreground trace records all three
fields, both energy ledgers and the linear-solver diagnostics.

Build the two Release libraries, then run:

```sh
verification/experiments/run_main_thermal_mega_scale.sh \
    "$PREVIOUS" "$CANDIDATE" /tmp/thermal-mega-proof
```

Both witnesses compile with the previous public headers. The runner
executes two sequential pairs per material case, reversing order
on the second pair. It records resident peak from `getrusage`
and virtual peak from Linux `/proc/self/status`. The separate virtual
budget is chosen strictly between the two builds' uncapped
measurements, then tested in fresh processes. It is not an RSS limit.

Two failure scenarios inject bad data into the last of 18,874,368
quadrature samples. Static preparation must reject a nonfinite source
before publishing any field. A negative dynamic conductivity at the
final endpoint must reject that endpoint and preserve only the
previously qualified initial and first-step fields. These are
separate from an allocation failure under a memory cap.

## Results on Linux x86-64 (GCC 14.2)

All eight uncapped runs met their original numerical and physical gates.
Fields, energy ledgers and CG diagnostics were byte-identical between
the two builds and both repeats within each material profile.

| Materials | Peak RSS, previous → candidate | Reduction | Peak virtual, previous → candidate | Solve time, previous → candidate |
| --- | ---: | ---: | ---: | ---: |
| static | 3,362.8 → 2,306.0 MiB | 31.4% | 3,797.6 → 2,420.4 MiB | 53.15 → 52.02 s |
| dynamic | 3,331.1 → 2,935.8 MiB | 11.9% | 3,825.9 → 3,281.1 MiB | 58.94 → 57.47 s |

Medians are from two launches per variant. Durations describe this
fixture and do not imply general throughput.

- **Static:** 532 total CG iterations; maximum field error 6.25e-10 K, signed reaction error 2.23e-07 J and balance residual 2.16e-07 J. With 3,108 MiB of virtual address space, the candidate produced the same 19,570,032-byte trace; the prior build failed with `std::bad_alloc` after 13,046,592 valid prefix bytes.
- **Dynamic:** 534 total CG iterations; maximum field error 7.62e-10 K, signed reaction error 4.45e-07 J and balance residual 4.37e-07 J. With 3,553 MiB of virtual address space, the candidate produced the same 19,570,032-byte trace; the prior build failed with `std::bad_alloc` after 13,046,592 valid prefix bytes.

At the last static sample both solves rejected the source before
emitting a field. The final dynamic error preserved the same **13,046,592-byte**
prefix in both builds (SHA-256 `1f2e493c5f512da5a2aff8b228adc6fbd5fba8d2294badd8bad5a3c652035966`).

[Measurements and full trace hashes](thermal-main-4m-scale.csv) ·
[Late-input rejection results](thermal-main-4m-scale-fault.csv).

The [native 4.72M checkpoint follow-up](thermal-main-mega-restart.md)
verifies a fresh-process resume with this same dynamic model.
