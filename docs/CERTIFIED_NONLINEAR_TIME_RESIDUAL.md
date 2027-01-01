# Certified continuous-time residual upper bound for finite passive graph reconstructions

The earlier nonlinear graph continuous-time audit used ordinary long-double residual calculations and an exact-in-real-arithmetic envelope. Even a rigorous enclosure of an affine envelope is insufficient to certify an upstream residual row calculated with rounded arithmetic. This additive native API instead encloses the entire construction: reconstruction state at dyadic midpoint, normalized derivative, passive sink, source, edge flux, threshold hinge, normalization, integration and accumulated error.

The declared finite real ODE is

    C_i x_i' + sum_j g_ij(x_i-x_j) + s_i x_i + h_i max(x_i-τ_i,0) = q_i,

where C_i>0 and g_ij,s_i,h_i≥0. Graph and source coefficients are constant within each supplied time step; binary64 state endpoints define a piecewise affine reconstruction v. For a maximal absolute component of x−v, monotonic passive edges and sinks give an upper Dini derivative bounded by max_i |v_i' + (F_i(v)-q_i)/C_i|. Thus the caller's valid initial infinity-norm error bound plus the integral of that normalized rate bounds the reconstruction error at every time through the represented interval. This is a statement about exact real solutions of the declared finite ODE, not a certificate of PDE spatial discretization/model discrepancy, uncertain physical inputs, hardware, or clinical performance.

Algorithm:
- Evaluate binary64 basic operations with outward interval enclosures using adjacent representable numbers (nextafter). Zero/identity arithmetic and exact opposite cancellation retain exact values when mathematically justified. Compute derivative intervals from original endpoints and duration, not a rounded substitute.
- Split outer time intervals dyadically, storing outward affine state midpoint intervals. Hinge activation/deactivation is considered definite only if the full state hull lies entirely on one side of the threshold. No floating crossing coordinate is treated as exact.
- For definite hinges the true residual is affine. Outward interval endpoint rows enclose exact residual endpoints; affine interpolation of the lower and upper lines then encloses exact residual throughout. The G8T02 signed-affine envelope integrator gives a sound upper bound on the absolute maximum of these enclosing lines. Independently compute the convex chord upper bound and take the smaller sound bound. If the inner integrator abstains or exhausts its budget, retain the proven chord or valid partial upper.
- For unresolved hinge activation after outer leaf/depth budgets, evaluate row intervals on the entire state hull and use their maximum absolute upper as a conservative rectangle. This remains sound; the result status is BudgetLimited rather than implying refined precision.
- Multiply by physical subinterval duration and accumulate, with outward upward rounding. A valid result is Certified or BudgetLimited. WorkBudget, ArithmeticRange and ArithmeticUnsupported return no partial trajectory. The upper bound includes the caller-supplied initial error; there is no correctness claim if that input is not valid.

Assumptions are checked IEC559 binary64, radix2, 53-bit mantissa, FLT_EVAL_METHOD=0, nearest rounding, gradual underflow, no fast-math and correctly rounded basic operations and nextafter; the standalone runner also disables contraction. Reductions assume ordinary sequential arithmetic. No guarantee under builds or hardware arithmetic environments that violate these assumptions. Values outside finite representable range are withheld, not clipped. Outer leaves/depth, step/node/edge, total endpoint/rectangle evaluation row ledger and inner affine-line/leaf budgets are explicit. Inner complexity is bounded by the chosen inner limits per affine leaf; the outer row ledger does not count inner hull operations. No universal tightness or performance guarantee.

Reproduce:

    bash verification/experiments/certified_nonlinear_time_residual/run.sh . /tmp/certified-time-O2 O2
    bash verification/experiments/certified_nonlinear_time_residual/run.sh . /tmp/certified-time-O1 O1

The independent oracle recomputes exact rational residual rows and all true threshold crossings, enumerates all pairwise signed-affine line crossings, integrates the exact real envelope, and checks exact binary64 upper containment step by step, including cumulative bounds. Actual native backward-Euler trajectories are reused from the existing nonlinear graph schedule, distinct from the continuous-time certificate; the separate DOP853/RK45 high-accuracy ODE replay checks sampled errors as an independent numerical sanity check, not as sole proof. Directed tests include hidden positive residual (1+2^-100)-1, where a naive rounded residual would be falsely zero; unresolved threshold fallback, zero-equilibrium, exact source-only trajectory, non-dyadic crossing, range and budget abstention, and unsupported rounding mode.
