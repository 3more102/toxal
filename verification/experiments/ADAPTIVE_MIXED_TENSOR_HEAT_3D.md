# Adaptive nonlinear 3D heat: oriented mixed-boundary reference
Run `ctest --test-dir <build> -R '^toxal_adaptive_mixed_tensor_heat_3d$' -V` with
`TOXAL_BUILD_TESTS=ON`. This is a manufactured case, not a field measurement or
an endurance benchmark.

Use the unit cube (48 tetrahedra, 27 nodes), with \(u=T-300=x+t^2\) from 0 to
0.4 s. Relative volumetric enthalpy is \(H=12u+u^2/2\); the material frame has
diagonal conductivity \((2,7,4)(1+0.1u)\). A rotation with cosine 0.8 and sine
0.6 gives the global first column \((3.8,-2.4,0)(1+0.1u)\).
The volume source is \(2t(12+x+t^2)-0.38\). The x faces use the prescribed
temperature, the y=0 face uses the exact inward flux, and y=1 uses a Robin
ambient that produces the opposite flux with h=4. The z faces are insulated.

The test integrates the computed P1 field's enthalpy independently with
barycentric moments rather than using the solver's frozen-capacity heat-content
diagnostic. It checks conservation across each accepted pair of half steps.
It checks source and Neumann energies against closed-form spatial integrals
evaluated at the actual backward-Euler sample times. It checks the terminal
physical enthalpy increase against \(12.5t^2+t^4/2\) and compares accumulated
Robin and x-face inputs to their analytic targets. The Dirichlet term remains a
discrete reaction, not an equilibrated face flux.

Linux Release reference, 48 tetrahedra:

| Local tolerance (K) | Accepted macro steps | Rejected attempts | Max accepted nodal error (K) | Final enthalpy error (J) |
|---:|---:|---:|---:|---:|
| 0.0016 | 9 | 2 | 0.006828 | 0.040327 |
| 0.0004 | 20 | 3 | 0.003309 | 0.019541 |
| 0.0001 | 39 | 3 | 0.001618 | 0.009506 |

The fine run's independent macro-step closure was approximately
4.5e-13 J, and the maximum prescribed-load discrepancy was 2.1e-17 J.
Removing the material rotation while retaining all inputs gave 0.14063 K
maximum nodal error despite near-roundoff closure. The local time estimator
is not a bound on global error. This test isolates temporal behavior on a
spatially affine field; the separate nonaffine oriented fixture covers spatial
refinement.

## Shape-changing conductivity during adaptive stepping

A second material retains the same diagonal and source but instead sets
(K_{xy}=-2.4-0.10u) and (K_{xz}=-0.30+0.04u), so the tensor cannot be
represented as a fixed tensor times a scalar. The y inputs are computed
from the new (K_{xy}); the z faces carry exact equal and opposite inward
fluxes from (K_{xz}) rather than being insulated. With `grad(T)=(1,0,0)`,
the divergence remains 0.38 because the transverse fluxes only vary with
(x) and (t). Geometry, capacity, analytic field and independent balance
checks are unchanged.

Linux Release reference, same 48 tetrahedra:

| Local tolerance (K) | Accepted macro steps | Rejected attempts | Max accepted nodal error (K) | Final enthalpy error (J) |
|---:|---:|---:|---:|---:|
| 0.0016 | 9 | 2 | 0.006869 | 0.040378 |
| 0.0004 | 20 | 3 | 0.003322 | 0.019500 |
| 0.0001 | 39 | 3 | 0.001625 | 0.009507 |

Across these runs, maximum independently evaluated macro-step enthalpy
closure was below 4.9e-13 J. At the tightest tolerance, freezing both
cross terms at 300 K while retaining the true source and boundary inputs
increased maximum nodal error to 0.005844 K (3.60 times), although
closure stayed near roundoff. A closed ledger alone therefore cannot
validate the constitutive law. This extension tests tolerance refinement,
not an asymptotic temporal-order claim or a performance benchmark.
