# Adaptive scalar 1D Bloch spectral interval screening

Scans a positive finite wavelength interval for declared fixed positive real
indices and nonnegative layer thicknesses in the existing scalar lossless
normal-incidence model. The point solver and fixed-index slope API remain
unchanged. This is a numerical coverage audit and observed-crossing finder,
not interval-certified arithmetic, a guarantee that all gaps were found, an
eigenmode solver in 2D/3D, or a dispersive-material model.

## Interval basis and algorithm

Let x=log(lambda), D=trace(P)/2, and delta_i=2*pi*n_i*d_i/lambda.
With one fixed diagonal similarity transform using n0 equal to the geometric
midrange of nonzero-width indices, each layer transfers as a real scaled
rotation and its derivative in delta has spectral norm at most
q_i=max(n_i/n0,n0/n_i). Its second delta derivative is minus the layer matrix.
For x >= log(lambda_min) on any interval, define p=product(q_i),
s=sum(delta_i(lambda_min)); then
|D'| <= p*s and |D''| <= p*(s+s*s).
This follows from differentiating the ordered product, using delta'=-delta
and delta''=delta and the matrix spectral-norm bound on half trace.

The scanner evaluates the log midpoint of the widest remaining interval.
It estimates the entire trace enclosure using the minimum of the global
first-derivative variation and, if the native tangent is available, the
midpoint derivative plus half the second-bound times the squared radius.
Native trace and tangent roundoff diagnostics and additional rounding
allowance are included. The diagnostics and computed floating bounds are
not mathematically directed-rounding certificates, so the report is
explicitly **screened** rather than certified. Pass intervals require the
estimated enclosure within (-1+tol,1-tol); gap intervals require strictly
above 1+tol or below -1-tol. No single midpoint class is enough.

Inconclusive spans are bisected or marked unresolved on specified log-width,
evaluation-budget, or representable-coordinate limit. Every wavelength in
the requested interval belongs to the contiguous partition, with no
dropped intervals and exact shared endpoint equality. A numerical range
failure at a point is retained as absent evidence. The API records sorted
unique samples, ordered leaf spans, budget use, unresolved log-width, and
observed pass/gap brackets from successive resolved samples. A bracket
contains a sign crossing (subject to numerical diagnostics); it need not
contain exactly one root. Opposite-sign gaps with no intervening resolved
pass sample and degenerate tangencies are not silently converted into
verified edge pairs.

## Interpretation and cost

A narrow gap may be found even where a uniform grid misses it because the
derivative bound prevents premature classification of surrounding intervals.
However user width/tolerance/budget and conditioning may leave a gap
unresolved. A no-bracket report is not proof that the spectrum has no gap.
All unresolved spans must remain visible to users. The spectral-grid study
compares adaptive intervals and fixed wavelength samples, not spatial FEM
mesh convergence or fabricated-device measurements.

The native scan evaluates O(E*N) layer operations for E sampled points and
N input layers, uses O(E) samples/leaves/priority queue storage and O(E log E)
queue/sort time. Its memory/time bounds depend on the configured evaluation
limit (3..1,000,000). The independent reference tests actual binary layer
parameters with high-precision complex characteristic matrices, and exact
ideal equal-optical-thickness quarter-wave interval extrema/edge locations.
Additional nonuniform stack checks sample seven positions per screened
interval; no completeness guarantee for general stacks.

An additional finite-stack comparison samples two sides of the observed
edges, for two declared index contrasts and 3/9 periods, using the existing
native scalar P1 Helmholtz solver on 8/16/32 cells per layer. Independent
analytic finite-stack reflection/transmission is the reference. This is
separate from the infinite-period Bloch classification; finite-stack
reflectance is not itself a proof of a gap.
