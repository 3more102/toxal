# Time-continuous residual audit of fixed-step 3D finite-volume heat

This is a January 1 reimplementation of the interrupted temporal residual research direction; it is not a recovery of byte-identical prior code or proof using prior data. The original experiment evidence remained separate.

The opt-in C++ `audit_transient_heat_3d` invokes the existing BE/CN stepper, retains the ordinary integration and energy ledger, and returns one additional row for each accepted step. No observer allocation occurs in the ordinary API. A rejected energy/linear trial contributes no residual row.

For the declared passive spatial discretization, M is positive diagonal, K is symmetric positive semidefinite, and q(t) is piecewise constant. In exact arithmetic, the transformed semigroup of dT/dt = M^-1(q-KT) is contractive in the M-norm. On an accepted time interval, reconstruct T_hat affinely between accepted temperatures, and let R(t)=M dT_hat/dt + K T_hat - q(t). Then
||T_hat(t)-T(t)||_M <= ||T_hat(0)-T(0)||_M + integral ||M^(-1/2)R(s)||_2 ds.
Here T(0)=T_hat(0) by definition, and the initial term is zero. The norm has units sqrt(J*K). On each constant-load subinterval R is affine, so convexity bounds its integral by its endpoint trapezoid. The audit splits at every true source and independently scheduled prescribed-flux switch. Calculations use the represented clock width, not an assumed exact step width. This detects unresolved temporal load timing even if the ordinary average-load energy ledger closes exactly.

The reported numbers are floating-point numerical estimates of that mathematical upper bound, not interval-enclosed certificates: represented face rates are rounded, endpoint norm and summation round, and no rigorous floating-point margin is included. They are **not** spatial continuum error bounds, physical validation, or unconditional error control. The method may be conservative (particularly CN whose reconstruction is only affine); validation applies to admitted passive fixed linear heat problems, not temperature-dependent nonlinear models. Extra storage is O(n) per step plus the output rows; work O(n) per constant-load subinterval. Ordinary solver choices remain unchanged.

## Reproduce

From the repository root, run:
```bash
bash verification/experiments/temporal_residual_audit/run.sh . /tmp/toxal-audit-O2 O2
bash verification/experiments/temporal_residual_audit/run.sh . /tmp/toxal-audit-O1 O1
```
Requires a C++20 compiler, Python NumPy/SciPy; no external data. Independent oracle reconstructs a uniform finite-volume line in a 3D unit box with heterogeneous capacity, scalar conductivity, scheduled volumetric/flux loads and a convection anchor. Dense BE/CN and exact-in-time piecewise matrix exponentials use a separate Python implementation. Repeated native solver results are compared against the ordinary native solver (bitwise fields, energy ledger and solver accounting), and against the independent numerical residual and mass-norm error. The native control also checks energy rejection doesn't publish an audit row.
