# Bound exact CSR cancellation by the last differing limb

Exact sparse row products accumulate positive and negative terms in
separate unsigned integer arrays. When their highest differing limb
has index `k`, both arrays have equal limbs above `k`. Select the sign
using limb `k` and subtract all lower limbs through `k`, preserving the
least-to-most-significant borrow chain. At `k`, the larger operand's
limb exceeds the smaller by at least one before the incoming borrow.
The outgoing borrow is therefore zero and all higher difference limbs
are zero. The search for the highest set bit can start at `k`. Equality
returns positive zero. Storage and the full-range exact overflow checks
are unchanged; this change doesn't relax the numerical guard or the
solver's residual certification.

The unit fixture exercises long borrow, equal high limbs and negative
zero. A separate independent exact rational oracle checks 26,030
signed magnitudes including long borrow chains, common high suffixes,
exact equality, both signs, all limb offsets, and halfway transitions
at the underflow, normal and overflow boundaries. Baseline, candidate
and ASan/UBSan candidate all matched the independently rounded binary64
bit patterns. The oracle, source fixture, and build/test logs are kept
with the measurement evidence.

## Measured thermal workload

Compared against the existing word-window implementation on Linux
Release, GCC 14.2, one Xeon Platinum 8573C logical CPU, with a 512 MiB
per-process address-space cap. Four AB/BA pairs at each size, using the
same manufactured conduction witness, analytical residual/flux gates
and field/face fingerprints. Paired decrease is one minus the median of
candidate-to-baseline ratios, not the ratio of reported medians.

| Cells | Seeded solve medians before → after (s) | Paired decrease | Faster pairs |
|---:|---:|---:|---:|
| 32,768 | 0.06323 → 0.05994 | 5.92% | 4/4 |
| 262,144 | 0.69394 → 0.64887 | 6.40% | 3/4 |
| 884,736 | 2.54063 → 2.21371 | 12.02% | 4/4 |

At 884,736 cells, seeded CSR product time fell 17.59% in paired median;
initial and final residual products fell 26.47% and 23.61%. The cold
solve there fell 7.83% in paired median, but middle-size cold results
were mixed (2/4 faster). The largest whole-process RSS median was
274,984 KiB before and after. Fields and face fingerprints, fixed stopping
threshold, true residual, iteration counts and heat-balance diagnostics
matched throughout. The largest seeded true residual was 7.32423e-9
against 1e-8; the maximum temperature error was 5.90290e-9 K. Linux
Release passed 637 unit cases and 78 CTest groups. These are results for
one thermal benchmark, not a platform-wide speedup or endurance result.
