# Conservative discrete thermal-error certificate

The reduced-basis acceptance flag is a residual tolerance, not a bound on
state or continuum error. This separate optional audit,
`certify_thermal_trial_3d(coupon, parameters, trial, maximum_l2_error_K)`,
provides a conservative **exact-real discrete P1** state error bound
under explicitly stated assumptions. It uses the binary64 mesh-coordinate
values and the rounded combined positive scalar cell conductivity/source
values produced by `make_affine_thermal_rise_problem_3d` as exact real
inputs. Consequently it also applies to any other finite trial field
on that space with exact homogeneous fixed-node trace, not only a
trained reduced basis output. It does not certify the approximate
floating-point full solver, continuum discretization, physical
temperature, material law, measurement or device safety.

## Coercivity proof

For tetrahedron K, the P1 gradient is constant. For every edge e=(i,j),
(u_i-u_j)^2 = (grad(u) dot (x_i-x_j))^2 <= |grad(u)|^2 |e|^2.
Write S_K=sum of its six squared edge lengths. Therefore its exact
conductive energy satisfies

    k_K |K| |grad(u)|^2 >= w_K sum_{e in K} (u_i-u_j)^2,
    w_K = k_K |K| / S_K.

Aggregate positive lower enclosures of these weights over incident
tetrahedra for each graph edge w_e. The assembled exact P1 stiffness
energy is at least the resulting weighted graph energy. For each free
vertex choose a path to an anchored vertex (zero trial/error trace).
The weighted Cauchy--Schwarz inequality gives

    |u_i|^2 <= R_i sum_{e in path_i} w_e (delta_e u)^2,
    R_i = sum_{e in path_i} 1/w_e.

Use a multi-root resistance path forest and upper enclosures of the
path resistances. Summing over free vertices, regroup by tree edge
and bound the coefficient on every tree edge by
M=max_e sum_{i: e in path_i} R_i. Because tree edges are a subset of
the assembled graph, ||u_free||_2^2 <= M u^T A u and therefore
lambda_min(A_free) >= 1/M. This proof does not require the tetrahedral
stiffness to be an M-matrix or acute mesh. It is conservative and can
be loose; shorter resistance paths may improve, but need not optimize,
the congestion. Actual conductivity positivity and anchored connectivity
are necessary. No estimated numerical eigenvalue is used in the certificate.

## Residual enclosure and bound

The exact P1 free residual r=A u_trial-b is enclosed directly, cell by
cell. Determinants, physical gradient cofactors, volume, local stiffness
action and constant P1 source integral |K| f_K/4 use interval arithmetic
with outward adjacent binary64 values. Edge-energy weights are rounded
down; path resistances, graph congestion and residual norm are rounded
up. The sqrt enclosures are checked by outward product comparisons.
This implements the exact-real discrete proof with finite arithmetic
under IEEE binary64 round-to-nearest and gradual underflow; unsafe
fast-math compilation or unsupported rounding environment is refused.
Any unrepresentable interval endpoint, determinant interval containing
zero, nonpositive weight enclosure or unanchored graph produces
`Unavailable` and absent bounds, rather than a false certificate.
Malformed input and nonzero anchored trial values are rejected.

For exact discrete solution u*, e=u_trial-u*, the SPD equation A e=r
on free nodes implies

    ||e||_2 <= ||r||_2 / lambda_min(A_free),
    ||e||_A <= ||r||_2 / sqrt(lambda_min(A_free)).

The returned upper enclosures use the computed lower coercivity bound
and upper residual norm. L2 here means the **Euclidean free-nodal** norm
(K), not the spatial integral norm. It also bounds every individual
nodal error. Energy norm has units sqrt(W K). A within-tolerance result
compares the nodal bound to the supplied absolute tolerance. AboveTolerance
does not prove actual error is too large; it only means this conservative
certificate cannot prove the tolerance. A certificate does not supersede
the separate ROM parameter-domain and residual decisions.

## Reproduction

Compile `verification/experiments/verify_thermal_discrete_certificate_3d.cpp`
against the native core and run in an existing output directory. It
repeats the documented classical reduced-basis coupon training and
heldout trials; reports separately the actual rounded combined cell
coefficients, certificate lower/upper bounds, decisions and timing.
The Python companion independently assembles conventional sparse P1
systems, computes approximate extremal eigenvalues and full-order
reference errors for all cases, and uses exact rational arithmetic
on binary64-encoded coordinates, coefficients and trial fields to
independently verify squared residual upper bounds for selected small
mesh cases. These checks are numerical validation of the implementation;
the conservative interval and graph derivation above is the discrete
mathematical guarantee. Timings include the separate audit and are not
a promised speedup.
