# Main-based streamed assembly with mixed Robin films

This witness qualifies the unchanged streamed candidate (`fbc4e7b`)
against the buffered control (`828fb1c` plus the evidence-only
`925e4a0`). It does not use encoded temperature, optional cache
eviction, an alternate CSR representation, or nondefault solver code.
Both executables are compiled with the buffered control's headers.

## Manufactured field and independent energy checks

On a 1 × 0.5 × 0.25 m box, let `g(t) = 1 + t/4`, `q(t) = 40 + 20t`,
and `T_R(t) = 300 - q(t)/10`. Conductivity is `g(t)` times the
left/right profile `k_0 = 10000/1`; capacity is `g(t)` times the
profile `c_0 = 4000/4`. Both jump at the mesh-aligned plane `x = 0.5`.
With `phi'(x) = 1/k_0` and `phi(0) = 0`, take

```text
T(x,t) = T_R(t) + q(t) [phi(x) - phi(1)]/g(t).
```

The spatial divergence of the conductive flux is zero. The volume
source is `d(c_0 g T)/dt`, which is affine in time, so its trapezoid
integral is exact. The left boundary has prescribed `T(0,t)`; the
right boundary is split into equal-area films. The lower film uses
fixed `h = 10` and ambient 300 K. The upper film varies both
`h(t) = 10 + 4t` and ambient `T_R + q/h`. Both have inward heat flux
`q(t)`; the left reaction is outward at the same magnitude. All
other faces are natural zero flux.

The two-step CN run checks three published fields against the
formula. It integrates storage analytically by evaluating the
piecewise-affine spatial field at each half's midpoint, then checks
source energy against its change, both signed boundary terms against
the exact trapezoid integral, and balance against zero. The maximum
allowed absolute discrepancies are 2e-7 K (field), 1e-5 J
(storage), 1e-6 J (left reaction and balance), and 1e-8 J (right film
and source). Results must be finite, the timeline complete, and
each CG residual within its unchanged stopping criterion.

## Reproduction

Build Release variants from the two revisions. In Linux, invoke:

```bash
src=verification/experiments/verify_main_mixed_film_scale_3d.cpp
c++ -O3 -DNDEBUG -std=c++20 -I"$CONTROL/include" "$src" \
    "$CONTROL/build/libtoxal_core.a" -o /tmp/thermal-film-control
c++ -O3 -DNDEBUG -std=c++20 -I"$CONTROL/include" "$src" \
    "$STREAMED/build/libtoxal_core.a" -o /tmp/thermal-film-streamed
bash verification/experiments/run_main_mixed_film_scale.sh \
    /tmp/thermal-film-control /tmp/thermal-film-streamed /tmp/thermal-film-evidence
```

The script alternates launch order with separate processes. Mesh
subdivisions are 64×64×32, 128×64×32, and 128×96×32. These are
selected refinements of one box, not a complexity or universal
speed claim. Peak RSS is for the whole process; the independent
`ulimit -v` test constrains virtual address space, not RSS.

The negative control injects negative conductivity on the last of
9,437,184 volume samples while preparing the final time endpoint.
Both paths must throw and must have published exactly the initial
field and the first completed step. The harness checks every byte
of that accepted trace prefix against the valid run.

## Verified results

Linux x86-64, GCC 14.2, two uncapped processes per build per size.
All field, ledger, residual, and iteration traces matched byte for byte.
The solver and tolerances were unchanged.

| Tetrahedra | Median peak RSS, buffered → streamed | Reduction | Median solver time, buffered → streamed |
| ---: | ---: | ---: | ---: |
| 786,432 | 1,118.1 → 715.8 MiB | 36.0% | 12.04 → 8.90 s |
| 1,572,864 | 2,241.1 → 1,431.8 MiB | 36.1% | 23.40 → 19.45 s |
| 2,359,296 | 3,363.3 → 2,177.3 MiB | 35.3% | 40.05 → 29.10 s |

On the largest case both builds used 420 total CG iterations.
Largest-case maximum errors were
`7.64e-10` K (field),
`1.36e-07` J (storage),
`2.83e-07` J (left reaction),
`6.08e-12` J (right film),
`1.46e-11` J (source), and
`4.19e-07` J (net balance residual).

Under the separate **2600 MiB virtual address-space cap**, the
streamed run emitted the same **9,910,512-byte** trace
(SHA-256 `66903181e0ce06d9a6e2aebdb4e99617efa345156a8bd83fe63ad31885bc6539`).
The buffered control exited with `std::bad_alloc` after emitting 3,303,456 trace bytes.
At a stricter 2300 MiB cap the streamed solver also exhausted
address space. Only its valid two-frame prefix was emitted.

Both last-sample faults threw and produced the same **6,606,912-byte**
accepted prefix (SHA-256 `4f7fe6b44bffab8c3b086a6def00f297594b73f8974e67b7e960237d47119631`).

[Per-run numerical evidence](thermal-main-mixed-film-scale.csv) ·
[Late endpoint rejection evidence](thermal-main-mixed-film-fault.csv).
