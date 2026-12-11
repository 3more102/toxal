# Optional low-memory IC(0) reuse policy

`TransientHeat3DOptions::release_obsolete_ic0_early` defaults to
`false`. With `true`, an operator-cache miss retires the old IC(0)
factor and its owned CSR instead of pinning them until the end of
construction of the next exact system. A miss already known from the
previous endpoint is handled before allocating new endpoint loads.
Otherwise, the normal exact endpoint check is performed first. An
unchanged operator key still keeps its factor. Different assembly
keys can sometimes yield identical CSRs, so this option may forgo a
factor reuse opportunity in exchange for peak memory headroom. It
does not change factor entries, convergence criteria, field
publication order, or energy checks.

On Linux, build the matching Release archive and use:

```sh
TOXAL_SCALE_STEPS=2 TOXAL_SCALE_VA_CAP_MIB=7800 TOXAL_SCALE_EARLY_RELEASE=1 \
  verification/experiments/run_thermal_scale30_probe.sh "$PWD" /path/to/new-output
```

The probe records the option and samples process RSS and virtual
size on the first capacity evaluation at each material time, in
addition to the existing accepted-field high-water series. The
material-stage values are individual samples, not peaks; the
accepted-field ledger remains the authority for claiming verified
solution progress.

## Validation and current limit

On a 786,432-tetrahedron, mixed-boundary dynamic-capacity problem,
two full steps are byte-identical in field history and energy/CG
ledger with the option on or off. At the first capacity evaluation
of step two, virtual size fell from 181,072 to 158,540 KiB. Whole-solve
peak virtual size fell from 248,332 to 205,748 KiB (17.1%) and peak
RSS from 241,688 to 199,124 KiB (17.6%). There was one run per mode;
the timing difference is not a performance claim. At the same mesh,
an imposed one-iteration CG cap preserved only the initial field and
produced no accepted energy entry.

A Release regression covers both equal and changing endpoints.
For a known miss, it checks that the old factor and operator owner
are dropped before the endpoint source is evaluated, without any
change in sample count, result, CG residual, or energy ledger. An
exact unchanged key still reuses its one factor across two steps.

On 30,081,024 tetrahedra at 7,200 MiB, this option alone was not
sufficient: the first step remained exactly equal to the verified
prefix, then step two reported `std::bad_alloc`. The sample at the
first second-step capacity evaluation was 5,442,596 KiB virtual
size, proving step two reached material assembly; the failing
allocation occurred later and its specific stage was not recorded.
This is not a completed two-step or continuous endurance result.

At 7,800 MiB, the two-step run completed under the option, whereas
the previous default run at that cap failed after step one. The
accepted prefix (field and ledger) is byte-identical across runs.
The second step is independently verified, not described as
byte-identical to an uncomputed default second step. GNU 14.2
Release, Linux 6.18.64 x86-64 on Xeon Platinum 8573C:

| Accepted steps | Solver time (s) | Peak RSS (KiB) | Peak virtual (KiB) | Temperature error (K) | Geometric wall energy error (J) | Closure error (J) |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 471.697 | 7,604,124 | 7,675,704 | 2.346e-10 | 3.321e-11 | 6.919e-11 |

The maximum true CG residual was 9.28e-14 with 575/574 iterations
in the two steps. This peak leaves about 304 MiB of address-space
headroom at the tested cap; it is not an estimate of minimum RAM.
Do not combine this with the earlier one-step runs for endurance
credit or extrapolate to native Windows.

The same option also passed a four-step native v2 checkpoint smoke
at 786,432 elements under 1,200 MiB: a fresh process matched both
remaining field frames and diagnostic rows exactly, and forced CG
failure and a corrupted CRC were both rejected. The uninterrupted
segment measured 8.925 seconds, not an hour.
