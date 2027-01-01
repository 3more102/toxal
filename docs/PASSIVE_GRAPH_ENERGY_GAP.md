# Stable certified primal–dual gap of a passive threshold graph

This independent numerical method certifies a variational objective gap rather than a point state or finite source response. For a finite graph with oriented edge incidence B and difference d=Bx, define

    Phi(x)=sum_e g_e*d_e²/2
           +sum_i (s_i*x_i²/2+h_i*max(x_i-τ_i,0)²/2-q_i*x_i).

All graph weights g, baseline sinks s and activated slopes h are nonnegative. Here "energy" means the declared convex mathematical potential, not physical heat, electromagnetic energy, or measured hardware. The primal minimizer need not be unique: the certificate bounds Phi(x)−inf Phi and does not imply a field-distance bound.

For a finite supplied edge dual p, set exact-real balanced sink dual y=q−Bᵀp (orientation adds p at a and subtracts it at b in Bᵀp). Fenchel inequality gives a dual lower bound -sum_e f_e*(p_e)−sum_i f_i*(y_i), where f_e(d)=g*d²/2 and f_i is the convex local sink potential. Finite dual-domain checks are essential:
- g=0 requires p=0.
- s>0 allows any finite y.
- s=0,h>0 requires y>=0.
- s=h=0 requires y=0.

All exact-real balanced sink values are enclosed with outward binary64 arithmetic. If interval arithmetic cannot prove the required zero or sign, the result is DualDomainUnavailable; no claim that the actual exact dual is infeasible is made merely from an unresolved bound.

Directly subtracting large primal/dual objectives can destroy a small gap. Instead evaluate a sum of nonnegative Fenchel/Bregman terms with outward enclosures. The edge term for g>0 is (g*d−p)²/(2g). Let u be any minimizer of f_i(u)−y_i*u. For s>0, the inactive branch is u=y/s when y<=sτ. The active branch is u=τ+(y−sτ)/(s+h). For hinge-only s=0,h>0, y>=0, use u=τ+y/h (also valid at y=0). If both slopes vanish and y=0, choose u=x. If uncertainty in y or sτ prevents branch classification, hull both candidate branches.

Writing H(v)=max(v−τ,0), N(v)=max(τ−v,0), the exact node gap is

    s*(x-u)²/2 + h*(H(x)-H(u))²/2 + h*H(u)*N(x).

This identity follows because y=s*u+h*H(u) and H(u)*N(u)=0. It eliminates subtraction of huge near-equal objective terms. Each nonnegative term is outward bounded by interval operations. Mantissas/exponents from exact frexp decomposition are used before the final power-of-two scaling to avoid intermediate overflow of squared residuals. Final ldexp is outward widened, including gradual underflow; unrepresentable ranges withhold the certificate. Summing nonnegative bounds gives a sound upper on the exact primal-dual gap, hence on Phi(x)−inf Phi. The convenience proposal p=rounded(g*(x_a−x_b)) is only a suggestion: verification is unchanged and does not trust this proposal.

Arithmetic requirements: checked IEC559 binary64, radix2,53 mantissa bits, FLT_EVAL_METHOD=0, round-to-nearest, gradual underflow, no fast-math, correctly rounded basic operations, nextafter and power-of-two ldexp. Standalone runner disables contraction. Arithmetic overflow, unsupported environment or work cap returns no partial certificate. The algorithm needs O(nodes+edges) storage and traversal, with explicit node/edge caps; no general tightness guarantee. Dual intervals may be conservative, especially at cancellation or branch ambiguities. No physical, spatial or model-uncertainty certificate, field distance, derivative, or continuum PDE claim.

Reproduce:

    bash verification/experiments/passive_graph_energy_gap/run.sh . /tmp/energy-gap-O2 O2
    bash verification/experiments/passive_graph_energy_gap/run.sh . /tmp/energy-gap-O1 O1

Independent oracle treats binary64 inputs as exact rational numbers, recomputes exact balanced duals, independently evaluates scalar conjugates from branch solutions, verifies the primal-dual identity and every per-edge/node upper. For strictly grounded positive-baseline cases it also enumerates all active masks and solves each rational system to compare the actual unique-primal-minimum suboptimality with the gap. Directed tests cover large common-offset cancellation, hinge crossing, sinkless/hinge-only dual domains, zero-weight edge, work cap, exponent-overflow avoidance and unsupported rounding mode. Native root fixtures retain numerical residual/dual-gap limitations; they are not physical measurements.
