# Adaptive heat with a rounded absolute clock

A float advancing from one timestamp to another does not guarantee
that the two *represented* substep widths equal half the requested
interval. Using nominal widths with sampled endpoint values can change
the computed heat input even when the conservation check closes for the
discretized loads.

The stress witness starts at absolute binary64 time `2^52` seconds,
requests a 5 s interval, and uses a unit tetrahedron with insulated
boundaries, unit volumetric heat capacity, zero initial temperature
and uniform source `q(t)=t-start` in consistent units. The midpoint
rounded on the native grid is 2 s from the start, so the two represented
widths are 2 and 3 s. The independent CN energy integral is
`(1/6)*5^2/2 = 25/12 J`, and the mean final temperature rise is 12.5 K.

| CN fixture | Old source (J) | New source (J) | Independent source (J) |
|---|---:|---:|---:|
| 5 s, midpoint rounds | 1.875 | 2.083333333333333 | 2.0833333333333335 |
| 4 s, exact midpoint | 1.3333333333333333 | 1.3333333333333333 | 1.3333333333333333 |

The old result in the 5 s case was 11.25 K (10% low) and was accepted
with the prescribed 1 K study tolerance. The corrected result is
12.5 K. Both binaries used the same real adaptive solver entry point;
this is a numerical range witness, not a typical time origin for
physical modeling.

For materially unequal represented widths, the trial replays the actual
three endpoints. The full-interval solver sees the realized width, and
two single-step solves use their respective widths. For convergence
order `p`, the leading refined/full error ratio is
`f=(h_left/h)^(p+1)+(h_right/h)^(p+1)`. The refined local error estimate
is the trial difference divided by `(1-f)/f`. The formula recovers the
ordinary equal-step divisor `2^p-1`. The BE test independently checks
both the right-rectangle heat input and this unequal-step correction.

The existing arithmetic is retained when each realized substep differs
from nominal by at most 256 times machine epsilon relative to its width.
If there is no representable midpoint (one clock tick in the negative
test), the study keeps its already published prefix and fails before
publishing a macro-step. This change is confined to the adaptive P1
transient path. It does not change the fixed solver's public time-grid
contract or claim a performance/endurance/Windows/vendor result.

Linux Release GCC 14.2: 662 unit tests and 104 CTest groups passed.
A matched build of the preceding v142 unit-test source against its
unmodified library matched five of the six earlier modal diagnostic
rows byte for byte. The tight BE row retained its 221 accepted/4
rejected steps and physical heat error; the maximum field error
changed by about 2e-15 K and the maximum closure error changed from
6.42e-17 to 4.72e-17 J. The modal witness remains within its original
independent energy and field tolerances.
