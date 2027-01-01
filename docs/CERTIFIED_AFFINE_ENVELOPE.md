# Outward-rounded affine absolute-envelope integral enclosure

The previous affine-residual hull algorithm integrates the exact real upper envelope but computes its line intersections using ordinary long-double arithmetic. This independent additive algorithm returns a rigorous enclosing interval for a **finite exact real affine model whose endpoint values are supplied as binary64 numbers**. It does not trust rounded crossing coordinates.

For a collection of lines on a dyadic interval I of width w, define f(t)=max_i |a_i + (b_i-a_i)t|. This is convex. Jensen gives the lower bound w*f(midpoint); the endpoint chord gives upper bound w*(f(left)+f(right))/2. If a signed line dominates every other signed line at both endpoints, linearity proves that line is the envelope throughout I and its integral is the endpoint average times w. Dominance is only accepted if it is proved by the interval bounds.

Arithmetic: each binary64 basic operation is enclosed by the adjacent representable floating-point neighbors using std::nextafter (exact zero/identity operations use exact results). Positive quantities are clamped below at zero only when their true mathematical value is known nonnegative. Midpoint intervals carry outward enclosure of each affine value; minima/maxima of absolute intervals enclose f. Lower/upper leaf integrals and their sum are outward rounded separately. Exact dyadic subdivision widths are representable through depth52. The independent trivial upper bound max absolute original endpoint magnitude further caps the upper bound. Tolerance is abs_tol + rel_tol*that scale, computed downward for status; enclosure width is computed upward. BudgetLimited still returns a sound interval but does **not** claim requested tolerance. ArithmeticRange/ArithmeticUnsupported withhold the usable interval.

Requirements: IEC559 binary64, radix2,53-bit mantissa, FLT_EVAL_METHOD==0 (no excess precision), round-to-nearest, gradual underflow, correctly rounded basic operations and nextafter; builds with fast-math are rejected, and the replay script explicitly disables fast math and FMA contraction. The function checks rounding mode and a gradual-underflow runtime probe. Changing the surrounding arithmetic environment concurrently or compiling in ways that invalidate those assumptions is outside the guarantee.

Complexity: O(n) per visited interval, O(n*depth) DFS storage, at most 2*maximum_leaves−1 nodes, explicit line, leaf and depth budgets. This is a finite real-arithmetic integral enclosure, not a certified estimate of upstream rounded graph residuals, uncertain physical data, or a continuum PDE. To certify a full graph-time reconstruction one would also need outward interval arithmetic for generation of its residual rows, geometry and event breakpoints; this API does not claim that.

Reproduce:

```bash
bash verification/experiments/certified_affine_envelope/run.sh . /tmp/certified-envelope-O2 O2
bash verification/experiments/certified_affine_envelope/run.sh . /tmp/certified-envelope-O1 O1
```

The oracle computes exact rational envelope integrals from all signed-line pair intersections, then verifies exact containment of every published binary64 enclosure and exact tolerance for every Enclosed status, including budget-limited cases, subnormal inputs and very large endpoints. The existing native ordinary hull estimate is recorded for comparison but is not the certification authority.
