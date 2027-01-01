# Transactional load continuation for the native radiative FVM

The existing direct passive radiative solver remains unchanged. This
new optional native driver traverses a declared affine load path,
from lambda=0 to lambda=1, while keeping the cell geometry, positive
scalar conductivity, side types and linear film constants fixed.
Each endpoint explicitly supplies uniform side loads (kelvin or
outward flux according to side kind), cellwise source and optional
convection/radiation law coefficients. Nonlinear side presence must
match at both ends. The spatial template must have empty source and
callbacks, preventing accidental double-loading or hidden stateful
boundary interpolation. The two exact endpoints are used without
interpolation rounding. This API does not interpolate arbitrary
spatial callbacks or models with changing topology.

First the actual native radiative corrector solves the initial load.
An accepted state's full reported flux and face audit had to pass the
direct residual and surface equation tests. Subsequent trial load
values are formed from the most recent accepted lambda and the
bounded step. The previous accepted temperature supplies a warm start;
two accepted states optionally provide a secant predictor in lambda.
An extrapolated predictor outside the explicitly declared positive
temperature window is rejected before any corrector and replaced by
the warm start. A failed secant corrector may retry the same lambda
from the warm start; every native invocation consumes one attempt
budget. No failed or rejected iterate replaces the previous state.

An individually converged corrector is still rejected if the maximum
absolute difference between its temperature and the starting predictor
exceeds the declared absolute/relative predictor-defect policy. This
is a load-path step-size control, not a bound on solution, discretization,
continuum or physical error. A rejection shrinks the step (bounded
clamp, using a first-order or secant defect heuristic where applicable).
A comfortably small accepted defect may grow the step within limits.
Only a lambda=1 accepted row qualifies the target. Attempt exhaustion,
minimum representable step exhaustion or unresolved initial state
are explicit; any retained last accepted solution corresponds only to
its returned lambda and is not a target result.

The full local surface audits and global nonlinear residual criteria
of the direct solver apply independently at every accepted point.
Accepted scalar audits and optional bounded temperature snapshots allow
replay. Predictor history and accepted state storage cannot be modified
by rejected attempts. Warm starts may be slower than a direct solve
when the latter already works; secant prediction may fail or increase
attempts under aggressive nonlinear controls. Finite budget success is
not guaranteed. The passive ideal scalar model excludes physical/device
certification, time evolution, fluid flow and full radiation transport.

See verification/experiments/radiative_continuation_2d for actual native
trajectory driver, independent SciPy sparse/Brent face closure checks at
each accepted point, predictor/rejection audit and an intentionally
unreachable-in-range target.
