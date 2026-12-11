# Transient heat: contrast, reference choice, and pre-publication balance limit

## New fixed-step API

Use `solve_transient_heat_3d_with_balance_limit(problem, max_abs_balance_joules,
options)` where downstream use requires a caller-specified **absolute** bound on
the discrete, per-step energy closure. The finite, nonnegative bound is
inclusive. The solver does not change the linear tolerance or repair a bad
field. It throws `TransientHeat3DBalanceLimitExceeded` with the 1-based step,
time, signed residual and bound **before** that step reaches `on_step`.
Frame zero is emitted normally and previously accepted callbacks are not
rolled back. An initially invalid limit fails before any callbacks. The
existing fixed-step, restart and adaptive APIs keep their behavior and
existing option/result layouts; the new entry point is fixed-step only.
Discrete closure is not a certificate for individual fluxes, mesh resolution,
temporal truncation or local errors. Choose a numerical budget for the actual
model and use independent checks where those quantities matter.

## Independent manufacture

Use a unit-length slab of area 1/8, two equal-length conductivity layers
`K=(ratio,1)`, capacitance density `C(x,y)=c(x)(1+y)`, `c=(4000,4)`,
and a matched Robin boundary on the right. The exact field is
`T=300+2t+(40+20t) phi(x)`, with `phi'=1/K` and `phi(0)=0`. It is P1
on the mesh, has continuous normal flux at the interface, and varies linearly
in time. Crank–Nicolson advances two 0.125 s steps from 0.25 s. Independent
storage/source formulas split at the interface and use exact centre-point
integration in each layer; signed left/right exchange is the area times
the midpoint-in-time flux times the step size. The geometric witness measures
each left-wall triangle's adjacent tetrahedral gradient directly from its
represented field. It never takes a residual of the assembled PDE matrix.
A second geometric evaluation uses exact nodal values rounded to binary64
before the same flux reduction. This shows how much error would exist even
with a perfectly rounded analytic field.

Three algebraically equivalent static-capacity formulations were tested:
absolute `T`, constant offset `T-300` and moving offset `v=T-(300+2t)`.
For a prescribed spatially uniform reference `r(t)`, static capacity `C`
requires the source adjustment `q-C r'(t)` as well as consistently shifting
initial, Dirichlet, and Robin ambient temperatures. The Neumann flux does not
change. For time-dependent capacity the conservative term is instead
`d(C r)/dt`; this case is **not** qualified here. Results at high contrast
apply to the referenced representation; reconstructing absolute binary64
temperatures before taking gradients can discard the recovered difference.

## Observed results (GCC 14.2, Linux, Release)

| Elements | Ratio | Formulation | Max reaction error (J) | Max direct wall flux error (J) |
|---:|---:|---|---:|---:|
| 786,432 | 1e6 | Absolute | 2.95e-5 | 2.92e-5 |
| 786,432 | 1e6 | Constant | 8.44e-8 | 8.43e-8 |
| 786,432 | 1e8 | Constant | 5.30e-6 | 5.37e-6 |
| 786,432 | 1e10 | Moving | 2.13e-12 | 2.14e-12 |
| 4,718,592 | 1e10 | Absolute | 1.01 | 1.01 |
| 4,718,592 | 1e10 | Moving | 3.01e-12 | 3.01e-12 |

At 4.72M elements CG accepted the absolute field after 524 iterations with
under 1.60e-8 K max nodal error. Nevertheless it exceeded the 1 μJ test budget
for both discrete closure and independent wall exchange. The rounded exact
absolute field alone had 1.76e-4 J error in wall exchange, but that doesn't
explain the much larger observed error. Moving-reference mode had 610
iterations, 1.54e-12 J balance residual and 1.12e-11 K referenced nodal error.
At 786,432 elements and 1e6, tightening relative tolerance from 1e-12 to 1e-14
(and absolute tolerance from 1e-13 to 1e-15) exhausted the 4,000-iteration cap
for the absolute formulation; the referenced formulation still passed.
The checked API rejects the absolute cases at step 1 for the selected 1e6
and 1e10 controls, so the only callback is the initial field; the corresponding
moving-reference cases preserve all three callbacks and identical reported
metrics.

A separate legacy mixed-boundary 786,432-element run on both archives
produced bit-identical field/ledger traces (SHA-256
`d37379e584a9a059c125c19b17b669c78d4a736d3bafbe7f3b1d4465dbf85bef`).
That checks compatibility for this fixture, not all meshes or platforms.
No adaptive output policy was changed.

Run `verification/experiments/run_main_thermal_offset.sh BUILT_CHECKOUT NEW_OUTPUT_DIRECTORY`
from the repository after a Release build. It runs the signed flux, closure,
tight-CG and callback controls and verifies the case matrix. The comparison
uses physical limits, not bitwise comparison across compilers. Exact measured
values and failure outcomes are in the paired CSVs.
