# Affine uniformization for a driven passive RC graph

For a declared finite graph, C_i>0, positive pair conductances and nonnegative sink conductances to zero reference, the system is x'=-C^-1 K x + q, q=C^-1 P, with constant signed input powers P, and sink energy z'=s^T x. Uniformization of the augmented affine state uses a nonnegative substochastic update of x's linear part; forcing and sink energy are accumulated in a recurrence. For a slice with mu=lambda dt, the kth iterate satisfies ||x_k||∞<=B+kQ/lambda and |z_k|<=sum(s)/lambda [kB + k(k-1)Q/(2lambda)] where B is starting max absolute field and Q=max absolute q. Bound omitted Poisson series using geometric majorants on the zeroth, first and second tail moments. Accumulate temperature errors across slices by contraction and propagate preceding temperature error into the next sink integral by dt*sum(s). Source-only isolated graph takes affine exact-real formula. Report weighted initial/final heat, injected energy, independently integrated sink energy and observed balance defect. Signed relative temperature and signed heat removal are permitted.

The analytical truncation estimates are evaluated numerically with long double and converted outward; they are not certified floating-point bounds. Rounding errors in the native calculation and independent solver can exceed the truncation estimate on small tails. Finite model only: no continuum, hardware or universal accuracy/speed claims. Unrepresentable states and explicit slice/term/operator budgets return empty fields. Native and independent tests compare signed source, isolated, stiff and equilibrium controls; zero-source retains compatibility with the earlier homogeneous uniformization.

Replay:
```sh
bash verification/experiments/driven_graph_uniformization/run.sh . NEW_OUTPUT O2
```
The scoped native tests include earlier source-free regressions. Independent SciPy augmented matrix exponential checks and selected 70-digit mpmath references use exact represented input values, including direct sink integral and energy bookkeeping.
