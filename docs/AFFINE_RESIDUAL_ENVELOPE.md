# Exact-in-real-arithmetic affine absolute residual envelope

The previous nonlinear graph time residual audit uses a conservative chord (trapezoid) upper estimate for each piecewise-affine normalized residual segment. The residual absolute maximum may change sign or dominating component inside a segment. This additive native algorithm computes the integral of the true affine-envelope model in exact real arithmetic, using a sorted upper hull of the positive and negative affine rows.

For line endpoints (a_i,b_i), construct the 2n signed lines ±(a_i+(b_i-a_i)t). Sort by slope, keep the largest intercept among equal slopes, then build a stack of active lines and increasing intersection coordinates. A new line removes any predecessor whose active interval is empty. Clip the upper hull to t∈[0,1] and integrate its active line segments. Complexity O(n log n) arithmetic, O(n) storage; no quadratic all-pairs intersections in the native algorithm. The exact trapezoid at global endpoints is an upper bound by convexity. The actual implementation uses ordinary long-double arithmetic with checked range and work limits; neither computed hull nor integrated value is an outward-rounded interval guarantee. Very small dominance intervals may collapse through rounding. The procedure withholds results on unrepresentable input/arithmetic, not falsely claiming universal exactness.

The companion graph audit uses the same declared finite passive ODE, fixed capacities, piecewise constant coefficients and piecewise-linear reconstruction as the previous T11 audit. It splits at all active threshold hinges, computes normalized residual affine endpoints, and integrates the upper envelope over each split. It also evaluates the original trapezoid audit for comparison, counts both rate passes against the work ledger, and applies a separate signed-line budget per envelope. In exact real arithmetic the result is a sharper estimate of the residual comparison bound on continuous trajectory error; floating results are diagnostics, not rigorous certificates of continuous, spatial or physical accuracy.

Reproduce:

```bash
bash verification/experiments/affine_residual_envelope/run.sh . /tmp/affine-envelope-O2 O2
bash verification/experiments/affine_residual_envelope/run.sh . /tmp/affine-envelope-O1 O1
```

The independent oracle deliberately uses the alternative brute-force rational method: enumerate every pairwise signed-line crossing, evaluate the true maximum line at every knot, and sum exact rational trapezoids on the complete partition. It also independently reconstructs graph hinge intervals from supplied native implicit endpoint data and compares to T11's independent adaptive ODE replay. Separate scalar Crank–Nicolson manufactured recurrences (analytically specified, not claimed as a new native CN solver) exercise sign-changing reconstructed residuals and compare to a 60-digit scalar exponential reference. Reported improvements are limited to these finite examples; actual backward-Euler trajectories may already have nearly exact convex chords, leaving little improvement.
