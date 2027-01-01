# Capacity-weighted finite-cell projection error audit

This native diagnostic complements capacity-weighted temperature remapping with a way to distinguish inevitable subcell information loss from error in an externally supplied destination field. It accepts two Cartesian grids with identical bounds, piecewise-constant source capacities C>0 and signed source scalar values u, plus arbitrary destination trial values v.

For a destination cell D, define overlap weights w_i=C_i |D ∩ S_i|, m=sum_i w_i and exact weighted mean μ=sum_i(w_i u_i)/m. The exact finite-model identity is

    sum(w_i (u_i-v)^2) = sum(w_i (u_i-μ)^2) + m (μ-v)^2.

The first term on the right is unavoidable projection loss for any single uniform destination value; the second is trial mismatch. The left is directly calculated finite-model discrepancy. The identity requires an exact μ. The implementation returns a binary64 mean, evaluates all three terms for that returned mean, and measures the relative identity defect rather than silently forcing equality. A halfway mean between adjacent binary64 values may generate a large relative identity defect near a tiny true variance. This is a deliberately exposed numerical limitation, not evidence of erroneous inputs or physical error.

The algorithm constructs one-dimensional monotone overlap sweeps, traverses the nonzero Cartesian product twice per destination cell, uses compensated centered moments for a large common offset and a compensated direct first moment for mixed signed fields. It avoids the unstable variance subtraction E[u²]-E[u]². All weighted squared differences and sums are evaluated in long double; range/budget failures abstain with empty fields. Complexity is O(source cells + destination cells + nonzero overlap terms), with each overlap visited twice. The documented work limit counts distinct overlap terms, not floating operations. This is not outward-rounded interval verification or a universal arithmetic error bound.

For C in J/(m³ K) and a temperature field difference in K, the squared discrepancy has units J*K. It is a weighted squared-error diagnostic, **not** physical heat energy or a continuum/spatial/time error certificate. No adaptive scheme, hardware measurements, material calibration, or PDE accuracy guarantee is implied.

Reproduce:

```bash
bash verification/experiments/capacity_projection_error_3d/run.sh . /tmp/projection-O2 O2
bash verification/experiments/capacity_projection_error_3d/run.sh . /tmp/projection-O1 O1
```

The independent oracle computes brute-force exact rational intersections and the exact rational weighted mean. It verifies the exact identity at that ideal mean, also evaluates all three terms at the actual returned binary64 mean, and compares native estimates without masking representability differences. Illustrations: two equal-volume cells with capacities1,9 and values100,300 produce projected mean280, projection loss18,000, trial mismatch32,000 at trial200 and direct discrepancy50,000. For values2^40−1 and2^40+1, true variance is1 while binary64 naive second-moment subtraction returns zero; the centered method retains1. For adjacent binary64 values at2^40 with midpoint mean, rounded decomposition defect is2/3 and is explicitly reported.
