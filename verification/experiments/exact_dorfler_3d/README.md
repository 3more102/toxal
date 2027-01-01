# Exact Dörfler bulk marking for finite tetrahedral indicators

The public marking contract specifies the smallest descending prefix
whose squared sum reaches theta times the total squared sum, with index
order for ties. The old normalized long-double accumulation could lose
positive small squares. Actual old native controls:
- theta=1, [1, 2^-100] selected 1 instead of 2.
- theta=0.5, [1, 1, 2^-100] selected 1 instead of 2.
- theta=1, [1, smallest positive binary64] selected 1 instead of 2.
- A one-box six-cell conforming refinement using the second scenario
  marked just one cell, resulting in 14 vertices and 22 children.

All finite binary64 squares are integer multiples of 2^-2148. Existing
134-limb integer product accumulation yields the exact total and each
prefix. For positive finite theta <= 1, decode theta as its exact
binary64 dyadic significand divided by a power of two. Multiply the
integer total by that significand (two extra words), right shift by its
denominator exponent, and add one if any discarded bit is nonzero.
This constructs ceil(theta * total_integer), so a comparison against
an integer prefix is exactly equivalent to the specified bulk condition.
For theta=1 every strictly positive term is necessary, allowing an
exact, sorted shortcut. Zeros are never marked.

The finite input indicators themselves may be estimates, and the marking
does not certify continuum error, solve a PDE, or improve mesh quality.
Existing refinement topology and boundary-transfer algorithms are
unchanged. This work fixes the existing finite selection contract.

Reproduction:
    bash verification/experiments/exact_dorfler_3d/run.sh /tmp/dorfler-O2 O2
    bash verification/experiments/exact_dorfler_3d/run.sh /tmp/dorfler-O1 O1

The independent Python Fraction oracle sorts the exact binary64 values,
squares each and multiplies the total by the exact rational representation
of theta. It checks exact minimal prefix selection including subnormal,
near-maximum, tied, adjacent-floating-threshold and dynamic-range inputs.
The 320 native cases include 20,005 finite indicators and 5,795 exact
minimal-prefix comparisons. Native topology is checked against explicit
marking and inherited uniform/local refinement tests. No physical
measurements or error-estimator accuracy claims.

The separate benchmark runner requires the exact unmodified parent
`src/fem/mesh_refinement_3d.cpp` from
3021cc33df11022c67dd56206a267809451baad6 and the O2 output directory.
It compares hashes/counts for ordinary positive inputs, five timing
samples per mesh size and theta. Host-specific timing is not a
general performance guarantee.

Observed native O2 same-count/hash timings are recorded in
`data/benchmark_host.csv`. For theta=0.5, exact vs historical medians
were 9.605 vs 2.100 ms (10k), 108.962 vs 32.591 ms (100k), and
108.822 vs 51.073 ms (300k). Theta=1 timings varied substantially on
this shared host despite the direct sorted shortcut; no speed claim is
made. The exact implementation prioritises the specified selection
contract; the existing test source emits inherited ignored-nodiscard
warnings, not warnings from the new implementation.
