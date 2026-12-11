# M2 reference: temperature-dependent anisotropic thermal physics

This is an independent manufactured **reference**, not evidence that the
current solver implements the law. The native adaptive heat API supports
prescribed-time coefficients, not unknown-temperature constitutive laws.
The adaptive electrothermal API can multiply a reference tensor by one
temperature-dependent scalar; it cannot vary the tensor shape or model
nonlinear thermal storage.

Run the reference with:

    python3 verification/experiments/check_thermal_m2_reference.py

On the unit cube, the reference temperature is a nonaffine quadratic in
space times a quadratic time factor above a 300 K reference. The exact
storage is H(T)=2 delta_T+0.1 delta_T² with c(T)=H'(T), not c(T)*T.
K(T) varies entrywise with temperature: the base tensor and slope tensor
are symmetric positive definite by strict diagonal dominance, and the
temperature rise never goes negative in the tested domain. Nonzero
off-diagonal entries materially affect the source. Outward flux is
q=-n·K grad(T); an equivalent Robin boundary with h>0 has
T_ambient=T-q/h. These exact data can drive a Dirichlet/Neumann/Robin
manufactured solver comparison on separate faces. A second insulated
uniform-heating control has the closed-form inversion H(T)=Q t.

The script checks the source against centered differences of storage and
flux, checks every face's Robin relation, and checks integral conservation
using independent tensor-product quadrature. Deliberate incorrect
outward-flux sign, c(T)*T storage, and diagonal-only tensor controls are
detected. The C++ experiments below use separate uniform-heating and
stationary mixed-boundary controls for the first solver checks.

## Automated checks

Build the native checks with `-DTOXAL_BUILD_TESTS=ON`, then run:

    ctest --test-dir build -L thermal_m2 --output-on-failure

The native `toxal_thermal_m2_enthalpy` group requires no Python. The separate
`toxal_thermal_m2_analytical_oracle` group is registered when a Python 3
interpreter is found; it uses only the standard library and never calls the
solver. If Python is absent, the command does not validate the independent
oracle. The two groups' deliberate negative controls are part of the checks,
not separate passing solver runs. The transient mesh sweep also refines
against the analytical field with adaptive time steps, so it is not a
pure spatial-order measurement. Small conservation closure alone is not
evidence of convergence of an individual boundary reaction.

## Uniform enthalpy solver experiment

This local research witness exercises the real production Backward-Euler FEM
inner solve, with a Picard loop and full-step versus two-half-step controller.
It uses the exact cancellation-free secant of H, evaluated from the two cell
means. That is exact for the uniform control tested here; the approach is
**not** asserted to be a pointwise enthalpy quadrature on a nonuniform field.

After configuring the Linux Release library:

    c++ -std=c++20 -O3 -Wall -Wextra -Wpedantic -Iinclude \
        verification/experiments/verify_thermal_m2_enthalpy.cpp \
        build/libtoxal_core.a -o build/m2-enthalpy
    build/m2-enthalpy

The insulated unit cube has initial temperature 300 K and volumetric source
6+6t W/m³, so the exact H rise is 6t+3t². The exact BE quadrature bias is
also known independently: add three times the sum of accepted half-step
widths squared. The witness compares the accepted temperature to both
inversions of H, and checks physical and discrete budgets without using
the reported assembled heat content as an enthalpy reference.

On 48 tetrahedra the tighter tolerance reduced continuum temperature
error from 0.00998953 K to 0.00249818 K at t=0.5 s. The controllers
accepted 16 and 64 steps, and rejected 4 and 6, respectively. In the
tighter run, independent enthalpy budget error was 5.82e-13 J; maximum
absolute inner balance residual was 1.14e-13 J. The uniform solution on
6, 48 and 384 elements agreed within 4.27e-12 K, a uniform-mode invariance
check rather than a spatial convergence result. A forced one-iteration
limit failed without committing a result; invalid heat capacity and an
indefinite tensor threw before a step could be returned.

The next section tests spatial convergence of a separate stationary
mixed-boundary control. A fully coupled nonstationary spatial case and
a general production nonlinear interface are not implemented here.

## Stationary mixed-boundary solver experiment

The same executable also solves the stationary t=0 slice of the
manufactured reference from its exact nodal initial data, with eight
Backward-Euler steps of 1/32 s. The exact continuum field is stationary
throughout, so this series isolates the spatial discretization in a
nonaffine field. It uses temperature-dependent full tensors sampled on
cell-mean nonlinear iterates, cell-average enthalpy, prescribed
temperature on x=0, convection on x=1, and flux on the four other faces.

| Tetrahedra | L2 temperature error | H1 seminorm error |
|---:|---:|---:|
| 48 | 0.0483233 | 0.213992 |
| 384 | 0.0126788 | 0.114073 |
| 3,072 | 0.00322597 | 0.0585997 |

Observed L2 orders are 1.93 and 1.97; H1 seminorm orders are 0.91 and 0.96.
The independent cell-average enthalpy budget error is at most 2.56e-13 J
over the three grids, and imposed Neumann input matches the separately
integrated reference within 5.56e-17 J per step. Keeping the same exact
data but deleting the tensor's cross terms increases finest-grid L2
error to 0.035623. The run does not verify a fully time-dependent
nonuniform field or pointwise nonlinear storage. Separate verification
of the actual Robin and Dirichlet physical fluxes is still open.

## Coupled transient mixed-boundary research experiment

The evolving manufactured fixture now drives the Picard/BE solver
with time-varying temperature, source, prescribed flux, and convection
data together. Tensor entries vary with the trial temperature rather
than a prescribed reference. The controller compares full and two
half steps, shrinks and grows its step width, and audits only the
accepted half steps. The fixture remains in the verification layer.

| Tetrahedra | Accepted/rejected trials | Final L2 | Final H1 seminorm | Pointwise storage gap |
|---:|---:|---:|---:|---:|
| 48 | 11/7 | 0.0604132 | 0.281448 | 2.3574e-3 J |
| 384 | 7/5 | 0.0183684 | 0.149785 | 6.5795e-4 J |
| 3,072 | 5/3 | 0.00725087 | 0.0770954 | 1.6911e-4 J |

A separate tolerance tightening on 384 elements (0.003 K to 0.00075 K)
increased accepted steps from 7 to 18 and lowered L2 error to 0.0164597.
Those errors include both spatial and temporal effects; the frozen study
above is the isolated spatial-order check.

The cell-average enthalpy heat ledger closes to 4.56e-13 J per half step.
An independent cube/face quadrature of the manufactured data catches
source, outward-Neumann, convection and constrained-node reaction
discrepancies. At 3,072 elements, cumulative source and Neumann absolute
differences from the independent endpoint rule are approximately
4.24e-8 J and 3.39e-15 J; net convection and Dirichlet reaction differences
are 0.00793 J and 0.01538 J. The latter is a weak reaction comparison,
not a claim about face-equilibrated physical flux.

The POINTWISE enthalpy check independently integrates H(T_h) exactly
on each uniform linear tetrahedron. Its nonzero gap from the ledger
measures the omitted within-cell variance; agreement with the
cell-average budget does not eliminate that gap. A pointwise storage
formulation and a general production nonlinear API are still open.

## Pointwise storage solver update

The C++ heat API now accepts an optional positive nodal P1 capacity field,
mutually exclusive with the three earlier capacity forms. This field is
assembled with exact tetrahedral cubic barycentric moments, on both static
and time-varying conductivity paths. For quadratic H, the cancellation-free
backward-Euler secant is affine in the old and trial P1 temperatures; its
nodal representation therefore gives an exact pointwise spatial storage
term. The nonlinear iteration and adaptive controller are still in the
verification layer, not part of a production nonlinear API.

On the same evolving mixed case and adaptive tolerances, the independently
integrated pointwise H change now matches the accepted heating ledger to
1.10e-13 / 4.27e-14 / 7.79e-13 J on 48 / 384 / 3,072 elements respectively.
The finest legacy cell-average negative control still misses the same
pointwise balance by 1.69e-4 J. The finest temperature L2 error is 0.00721986;
tightening the controller on the 384-element mesh reduces L2 from 0.0181994
to 0.0163536. The finest net Robin and weak Dirichlet reaction discrepancies
are 0.00784 and 0.01537 J, respectively, not roundoff. The new storage
result does not imply independently exact wall flux or a general
nonquadratic H law.

## Reusable nonlinear single-step interface

`solve_nonlinear_heat_step_3d` now assembles and solves one implicit heat
step through the checked library API. Callers supply a full SPD tensor
as a function of temperature, and a positive cancellation-free
enthalpy secant. Iteration, relaxation, convergence and frozen
heat-budget limits are explicit. The accepted old state is never
changed in place. A nonlinear iteration limit returns the same field
and time, with no budget for the unaccepted trial. A conflicting
material, inconsistent starting Dirichlet field, invalid secant,
non-SPD tensor or failed inner solve is an error.

The evolving mixed-boundary experiment now uses this library interface.
At 3,072 tetrahedra its independent quadratic storage discrepancy
is 1.30e-12 J, versus 1.69e-4 J for the retained cell-average control,
and its temperature L2 error is 0.00721986. The stationary/insulated
controls remain independently checked. The inner solver's reported
absolute heat-content value is not absolute thermodynamic enthalpy.
Nodal interpolation of the secant is exact for quadratic H, not
necessarily for other material curves. The adaptive controller still
lives in the verification harness; this new API is fixed-step.

## Reusable adaptive trial

`try_adaptive_nonlinear_heat_step_3d` now owns the full-step versus two
half-step decision that was previously made in the experiment. The library
returns the nodal max-norm temperature estimate and a suggested next
width. On acceptance it exposes exactly the two fine states and frozen
ledgers. On either temporal-error rejection or a Picard iteration cap it
leaves time and the caller's initial field unchanged and returns no
ledger. The study driver still sets the horizon and the permissible step
range; there is no global time-error guarantee or adaptive restart format
in this interface.

The mixed transient reference now exercises this library path directly.
On 48, 384 and 3,072 tetrahedra, the library accepted 11, 7 and 5 trials
and rejected 7, 5 and 3, respectively. The independent final temperature
L2 errors were 0.0599225, 0.0181994 and 0.00721986 K; the finest
pointwise enthalpy comparison was 1.30e-12 J. The separate analytical
wall-flux discrepancies remain finite and are reported separately.
The retained cell-average control still uses the experiment controller.

## Nonquadratic enthalpy: independent bound on the nodal secant

`toxal_thermal_exponential_storage` exercises the production nonlinear
Backward Euler API for two 0.25 s steps with
\(H(T)=30[\exp(0.08(T-300))-1]\) J/m³. The secant callback uses the stable
`expm1(z)/z` ratio and the derivative at identical endpoints.
The exact field is \(T(x,t)=300+g x+6t\) K on the unit cube, with
\(g=0\) or 10 K/m and scalar conductivity 2 W/(m K). All walls are
insulated for the uniform case; in the nonuniform case the two x walls
have opposing outward rates of +20 and −20 W and the other walls are
insulated. The manufactured volume source is the exact backward storage
difference divided by the step width. This isolates spatial interpolation
and does not claim temporal convergence for this particular case.

The exponential's cube integral has a closed form. An independent
6×6×6 Duffy–Gauss rule integrates the physical \(H(T_h)\) of the returned
P1 temperature and is first checked against that closed form on each
mesh. The separately reported physical ledger gap is not the inner
solver's much smaller assembled closure. Worst values across both steps:

| Tetrahedra | Nodal temperature error (K) | Physical energy gap (J) | Assembled gap (J) |
|---:|---:|---:|---:|
| 48 | 0.0365222 | 0.0867219 | 1.82e-13 |
| 384 | 0.00897811 | 0.0219344 | 2.23e-13 |
| 3,072 | 0.00222968 | 0.00549995 | 7.12e-13 |

Observed refinement orders are 2.024/2.010 in nodal temperature and
1.983/1.996 in the physical energy gap. The fine-mesh gates are
0.0025 K nodal error, 0.006 J physical nonclosure, and 1e-6 J source error.
Uniform heating yields 2.3e-12 K and 3.4e-12 J, respectively. A deliberately
frozen-capacity control still closes the assembled ledger to 1.6e-13 J but
fails independently by 0.391 K and 0.956 J. The nonuniform result measures
the expected approximation of a P1-interpolated nonlinear secant: it is
**not** exact pointwise conservation for general H, nor a guarantee for
phase change, discontinuous laws, or stronger material contrast.

Reproduce with the repository's normal CMake build with tests enabled,
then run `ctest --test-dir build -R toxal_thermal_exponential_storage -V`.

A separate concave exponential control uses (H(T)=-30\operatorname{expm1}[-0.08(T-300)])
with positive but decreasing capacity. Both signs use the same
production Picard step and independent exponential integral. At 48,
384, 3,072 and 24,576 cells, decreasing-capacity temperature errors
were 0.044976, 0.011297, 0.002826 and 0.0007064 K, and physical
energy gaps were 0.03064, 0.007753, 0.001944 and 0.0004864 J.
Final observed orders were 2.0000 and 1.9989; assembled balance on
the finest mesh was 8.61e-12 J. The uniform decreasing-capacity case
passes independently; a frozen-capacity substitute misses by 0.333 K
and 0.452 J despite an almost exact assembled ledger. The decreasing
case does not meet the older 0.0025 K bound at 3,072 cells, so the new
case was refined rather than weakening that original gate. This is
verification of a new constitutive response, not a change to the solver.

## Optional physical storage audit and limit

The nonlinear step can now audit the enthalpy carried by the **returned**
P1 fields, separately from the frozen linearized ledger:

```cpp
NonlinearHeatStep3DOptions options;
options.audit_physical_storage = true;              // report only
// Alternatively, enforce an inclusive absolute bound; this also enables the audit.
// options.max_abs_physical_balance_joules = 1e-3;
const auto trial = solve_nonlinear_heat_step_3d(problem, material, options);
```

The audit integrates `enthalpy_secant(T_old, T_new) * (T_new - T_old)`
over each tetrahedron with a 5×5×5 Gauss–Legendre Duffy rule, rather than
interpolating nodal secants or subtracting absolute enthalpies. The rule
integrates reference-simplex polynomials up to degree seven in exact
arithmetic. For other material laws this is quadrature, not a certified
error bound. An audit compares that storage estimate against the reported
source, Neumann, Robin and constrained-node reaction energies. It does not
independently validate those loads or imply face-equilibrated Dirichlet
flux. The audit does not change the nonlinear equations or make the
existing discretization exactly conservative for a general enthalpy law.

If the physical limit is exceeded, the converged trial throws
`NonlinearHeatPhysicalBalanceLimitExceeded` with the measured signed
residual, time and applicable limit. This aborts the entire adaptive
advance, even when triggered by its coarse witness, instead of silently
retrying a trial that failed the caller's independent acceptance policy.
No field or ledger is committed; an accepted advance exposes the
optional audits for both retained half steps. Without the option, there
is no extra constitutive sampling, and results contain no audit.

The audit invokes the same deterministic material callback at interior
temperatures. No claim is made that an incorrect user-supplied material
law can be detected without further independent evidence. The tests use
both signs of exponential curvature and compare against the independent
6×6×6 exponential enthalpy quadrature. Run the default and audit witnesses
with `ctest --test-dir build -R toxal_thermal_exponential_storage -V`.

For the two exponential laws the optional audit agreed with the
independent integral within 2.94e-14 J across 48–24,576 tetrahedra. A
four-point-per-axis preliminary rule missed the predeclared 1e-10 J
reference bound; five points passed without relaxing that bound. At
48 elements a 0.01 J physical budget rejected both signed test cases
with audit residuals of −0.0769027 J and −0.0306425 J even though the
frozen residuals were below 1.81e-13 J. The same rejection left the
adaptive controller's time, proposed step, counters and temperature
unchanged.

Four paired, alternating Release runs on one Linux Xeon 8573C logical
CPU (GCC 14.2, 768 MiB address-space cap) gave 1.7318 s median for the
default witness and 2.0118 s with the audit and its added gate
controls: +15.03% median paired wall time. Maximum observed process
RSS was 11,648 KiB in each mode. This measures the entire verification
driver, not the quadrature in isolation. Non-audit diagnostics and the
solved field/ledger fingerprints did not change. Linux verification:
639 unit cases, 87 CTest groups, plus the signed exponential audit under
ASan/UBSan for the nonlinear step and witness translation units
(other static library objects linked uninstrumented; no leak check).

## Optional interior integration in the mass matrix

Set `NonlinearHeatStep3DOptions::integrate_enthalpy_capacity = true` to
evaluate the enthalpy secant at positive interior quadrature points
during **each** Picard assembly, rather than interpolating from the
vertices. The element contribution is the positive weighted sum
`sum_q J*w_q*C_secant(T_old(q),T_iterate(q))*phi_i(q)*phi_j(q)`.
The lower triangle is accumulated first and mirrored exactly; the
shared CSR, boundary reduction and heat ledger use this same mass.
Only per-element values are kept during assembly, not a mesh-wide
sample array. Conductivity still follows the pre-existing cell-mean
constitutive path; source and boundary quadrature are unchanged.

The legacy nodal integration remains the default and exactly integrates
the secant for the quadratic enthalpy case on P1 temperature fields.
The new option trades more callback evaluations for lower constitutive
quadrature error on smooth nonquadratic laws. It does not eliminate
source/time discretization error, certify general nonsmooth material
curves, or imply exact pointwise or face-flux conservation. Use the
separate physical audit with an application-appropriate tolerance to
check the accepted solution and the load balance.

The matched verification uses the same increasing/decreasing
exponential laws, tetrahedral meshes and controls for both assembly
modes, and evaluates storage with the existing separate six-point
tensor quadrature (six Gauss points per Duffy coordinate). Run
`toxal_thermal_exponential_storage --legacy-grid` and
`toxal_thermal_exponential_storage --integrated`, or run
`ctest --test-dir build -R toxal_thermal_exponential_storage -V`.

### Matched assembly results

At 24,576 tetrahedra, the increasing-capacity case reduced maximum
physical balance gap from 1.37602e-3 to 1.43121e-11 J, and the
decreasing-capacity case reduced it from 4.86360e-4 to 2.70788e-11 J.
Maximum nodal errors dropped from 5.56189e-4 to 1.27031e-7 K and
from 7.06417e-4 to 4.49983e-8 K respectively. All eight combinations
of mesh and material improved physical balance. Independent
verification changed neither the source nor its discretization error;
for example, the increasing-law source gap on the finest mesh
remained 5.31609e-9 J. All seven archived v111 nonuniform results
were reproduced exactly with the default assembly.

In four alternating paired Release runs of that complete eight-case
fixture on one logical Xeon Platinum 8573C CPU (GCC 14.2 Linux;
768 MiB virtual-memory cap), median wall time was 4.0412 s for nodal
capacity and 13.7929 s for interior integration, a 3.40× median paired
cost. Results repeated exactly within each mode. This is an
accuracy-first option, not a speedup. Linux passed 640 unit cases and
88 CTest groups. The integrated witness also passed ASan and UBSan
with its linear/nonlinear thermal translation units instrumented
(other linked objects uninstrumented, no leak check). These results
apply to the tested smooth exponential laws and are not long-duration
or native Windows measurements.

### Exact matrix oracle and rejected performance experiment

A separate regression integrates a positive fifth-degree barycentric
capacity on a skewed single tetrahedron. It checks all 16 symmetric
mass entries against closed-form factorial moments (degree seven after
multiplying by the basis pair), both element orientations, and exactly
one material sample at each of the 125 points. It checks the actual
consistent mass independently of the physical storage audit.

Precomputing the ten weighted basis pairs at each quadrature point was
tested and **not retained**. Four matched Linux/GCC Release pairs of
the full eight-case integrated fixture (one pinned Xeon 8573C logical
CPU, constant build flags, 768 MiB virtual limit) gave median elapsed
times of 11.5470 s for the existing loop and 13.2321 s for the moment
table, 14.94% slower by paired median and slower in all four pairs.
Peak observed RSS reached 12,800 KiB for both variants. The table's
multiplication order changed 14,303 of 23,176 temperatures, but no
value by more than 4.55e-13 K; energy-ledger deltas stayed at or below
5.69e-12 J, and Picard iteration counts agreed. The optimization was
dropped, so it does not affect production rounding or throughput.

## Tabulated capacity crossing interpolation knots

The separately compiled `toxal_thermal_tabulated_storage` witness
loads the production material-table reader with positive heat capacity
2 J/(m³ K) below 302 K, a linear ramp to 5 by 304 K, and a constant 5
above it. The exact field on the unit cube is (301.2+3.1x+4t) K.
With constant conductivity, the two opposing normal fluxes cancel.
The manufactured source is the backward storage difference of the
exact field, so this isolates spatial/constitutive effects, not
time-integration order. Knot planes cross cells and move relative to
the grid between endpoints.

The independent oracle uses the exact divided-difference formula
for a truncated power integrated over a P1 tetrahedron, rather than
the solver's Gauss points. Its mesh integral also agrees with a
separate closed-form cube integral at both endpoints. The physical
ledger discrepancy below is relative to the discrete source input,
not the independently reported error in integrating that source.

| Tetrahedra | Nodal error, default / interior (K) | Physical balance gap, default / interior (J) |
|---:|---:|---:|
| 48 | 4.385e-2 / 2.392e-3 | 8.646e-2 / 1.120e-5 |
| 384 | 9.181e-3 / 2.668e-4 | 2.345e-2 / 1.130e-6 |
| 3,072 | 2.242e-3 / 2.113e-5 | 6.348e-3 / 6.521e-8 |
| 24,576 | 5.362e-4 / 1.727e-6 | 1.514e-3 / 4.928e-8 |

The independently measured source error is unchanged (3.77e-6 J on
the finest mesh). The opt-in audit and the mass quadrature share the
same integration family and can nearly agree with each other without
accurately integrating through a knot: on the largest case its
reported storage differs from the exact simplex integral by
4.92e-8 J. This is a concrete limitation of the quadrature, not an
exact-conservation claim for a general table or phase transition.
No production solver settings or default paths changed.

Reproduce with `ctest --test-dir build -R toxal_thermal_tabulated_storage -V`
and `build/toxal_thermal_tabulated_storage 16`.

The complete two-method witness (two time steps each) at 24,576
tetrahedra took 10.46 s median across two runs on one pinned Linux
Xeon 8573C logical CPU with GCC 14.2 Release, 768 MiB virtual memory
cap, and 10,380 KiB maximum observed process RSS. Both runs at each
of the four sizes had identical scientific output. The Release
suite passed 641 unit cases and 89 CTest groups; the 384-element
two-method witness also passed ASan/UBSan with the oracle/witness
translation unit instrumented (linked library uninstrumented; no
leak check). No long-duration or Windows result is inferred.

### Audit with different interior samples

For high-order assembly the default five-point-per-axis audit shares
the assembly quadrature. To reduce dependence on those same samples,
select `options.audit_quadrature = NonlinearHeatAuditQuadrature3D::Gauss8`
when enabling the storage audit or its acceptance limit. The alternative
uses 512 instead of 125 interior samples per tetrahedron per audit.
The consistent mass and Picard iteration are not changed. As with
Gauss5, the result is only a quadrature estimate, not an error bound.

The exact tabulated-capacity oracle measured absolute differences
between audit and independently integrated P1 enthalpy:

| Tetrahedra | Gauss5 error (J) | Gauss8 error (J) |
|---:|---:|---:|
| 48 | 1.12032e-5 | 1.08143e-6 |
| 384 | 1.12966e-6 | 1.39673e-7 |
| 3,072 | 6.52478e-8 | 4.12655e-8 |
| 24,576 | 4.92320e-8 | 6.47014e-10 |

In the finest case the original audit reported closure near
8.08e-11 J despite the independent physical discrepancy of
4.93e-8 J. Gauss8 measured 4.89e-8 J, without changing temperatures
or the assembled ledger fingerprint. The 384-element test also
checks that a 3e-7 J audit limit accepts both steps with Gauss5 but
rejects under the Gauss8 diagnostic, leaving the caller's input
field untouched. Smaller error here does not establish uniform
convergence for arbitrary material laws or mesh/knot alignments.

Default-rule observations reproduced the prior checkpoint exactly
on all four sizes. Two repeats per size produced identical scientific
text and thermal/assembled-ledger fingerprints. The full three-case
witness ran in 21.20 s median with a peak RSS of 10,896 KiB at 24,576
tetrahedra (one pinned Xeon 8573C Linux CPU, GCC 14.2 Release,
768 MiB virtual limit); that elapsed time is not an isolated audit
benchmark. Linux passed 641 unit cases and 89 CTest groups. The
384-element witness and nonlinear solver translation unit passed
ASan/UBSan (LeakSanitizer off; other linked objects uninstrumented).

### Nonlinear step profiling

Set `NonlinearHeatStep3DOptions::collect_timings` to return steady-clock wall
times for frozen constitutive sampling, the entire sequence of inner solves,
the linear-solver portion of that sequence, and the independent energy audit.
The total starts after input validation and includes the frozen problem copy,
fixed-point checks, and relaxation; stages do not necessarily sum to it.
Subtracting the linear-solver time from the inner time includes assembly,
validation, loads, diagnostics and setup, not just sparse matrix assembly.
The independent audit remains off unless requested, and its time is zero if
not run. Timings are available on iteration-limit returns but not exceptions.
Without profiling no clocks are sampled by this API or its inner solver.

To profile the same tabulated material witness:

```sh
./build/toxal_thermal_tabulated_storage 16 --profile > witness.csv 2> stages.csv
```

Scientific results still go to stdout. Profiling writes two stderr rows per
method (one per accepted physical step), with columns:
`tetrahedra,integrated,audit_points_per_axis,step_index,picard_iterations,total_s,frozen_material_s,inner_s,inner_linear_solve_s,physical_audit_s`.
The coarse witness's extra acceptance-gate checks are not included in the
profiling rows.

Two repeats each (v115 binary, new binary with profiling off, new binary with
profiling on; order reversed for the second block) produced identical
scientific CSV bytes at 3,072 and 24,576 tetrahedra, including temperature and
ledger fingerprints. See [raw runs and stage samples](thermal-m2-stage-timings/).
Measurements used Linux x86-64 Release, GCC 14.2, one pinned logical Xeon
Platinum 8573C CPU, and a 768 MiB virtual-memory cap.

At 24,576 tetrahedra with interior capacity integration and the five-point-per-axis
audit, two steps took a median 8.830 s: 8.375 s inside the frozen step calls,
of which 0.365 s was the linear solve, and 0.434 s in the audit. Thus the
measured priority is non-solver work inside the frozen steps (8.010 s, about
91% of the total); a finer breakdown is needed to separate constitutive sampling,
assembly, boundary/load work, and diagnostics. The eight-point-per-axis audit
alone took 1.795 s. The whole three-method witness took 21.04–21.87 s and
peaked at 11,648 KiB RSS in every 24,576-element run, including with profiling
off. These repeats do not establish a speedup or overhead bound; this work
adds measurement only, not a different solver or an endurance qualification.

### Breaking down frozen-step preparation

The profile now appends `prep_s,volume_s,sampled_s,csr_s` to each stderr
row; existing scientific stdout is unchanged. Preparation timing includes
mesh and boundary validation, initial state projection, mass/stiffness and
load assembly, and preparation of the mass row sums. The volume traversal
includes local operators, load work and CSR insertion. Sampled capacity
is nested inside that traversal: its time includes constitutive callbacks,
the local quadrature/mass accumulation, and conversion of the resulting
matrix. CSR finalization times construction of the final static matrices,
not insertion during the element traversal and not the mass row sum.
Time in these categories must not be summed with their parents. Per-element
clocks are used only in profiling mode for the sampled mass; this is
diagnostic instrumentation, not a claim about uninstrumented overhead.

On the 24,576-element tabulated case using Gauss5 storage audit and sampled
capacity, two accepted steps (25 total Picard iterations) took a median
9.414 s: preparation 8.456 s, volume traversal 8.089 s, and sampled local
capacity accumulation 7.571 s (80.4% of nonlinear step time). Nested
measurement explains the main cost: finalizing the static CSR matrices alone
took only 0.036 s, and the linear solve took 0.401 s. The finding is about
this material law and sampled-capacity configuration, not an argument to
change quadrature or assume tabulated callbacks alone take the entire 7.571 s.
With nodal capacity, there is no interior sampled work; total 1.704 s is not
an accuracy-equivalent comparison.

The [raw preparation timing runs](thermal-m2-preparation-timings/)
use the same Release settings, logical CPU and 768 MiB virtual-memory cap
as the previous witness. At both 3,072 and 24,576 tetrahedra, two profiled and
two unprofiled runs matched the prior scientific stdout SHA-256. Peak RSS
was 12,160 KiB per run. The largest profiled whole-witness runs varied from
20.247 to 24.259 s; the unprofiled runs took 20.115 to 20.186 s. Two repeats
and that variation do not isolate the cost of adding per-cell timing.

### Tabulated capacity lookup fast path

The read-only material table now locates the left interpolation interval
once, walks each crossed knot once, and evaluates capacity alone rather than
also interpolating six conductivity components. The same endpoint tests,
linear interpolation, midpoint and weighted mean preserve the existing
numerical definition, including equal or reversed temperatures. Neither
the quadrature rule nor the number of material evaluations changes.

In [paired Release runs](thermal-m2-capacity-lookup/paired.csv) with the
same witness object and core archive, replacing only the tabulated-material
object (same -O3, -DNDEBUG, -fPIC) reduced median whole-witness latency
from 2.541 to 1.791 s (29.5% median paired reduction; 3/3 wins) at 3,072
tetrahedra and from 20.270 to 15.120 s (25.4%; 2/2 wins) at 24,576.
Each pair matched the scientific CSV SHA-256; 24,576-element process peak
RSS was unchanged at 12,032 KiB in these runs. These are short Linux
benchmarks of the three-method knot-crossing witness on one pinned CPU,
not a speed claim for arbitrary nonlinear laws, meshes or an endurance
test. The material unit regression independently integrates the overlap
with each affine segment, including adjacent representable temperatures,
exact knots, reverse intervals and a high-capacity overflow control.

The [normally linked rebuild](thermal-m2-capacity-lookup/rebuilt.csv) also
reproduced the 24,576-element stdout hash with profiling off and on. Those
confirmation runs overlapped the test build/suite and are not used for the
latency estimate above.

### Maximum-table interval witness and performance boundary

`toxal_thermal_tabulated_intervals [rows [--benchmark]]` uses the public reader
on nonuniform 17-, 257- or 4,096-row generated tables (4,096 is the reader
limit). For each table an independent oracle clips every affine segment
to the query interval and integrates its overlap directly. Each of the
four query distributions has 1,024 deterministic input pairs: in-cell,
up to seven intermediate cells, nearly full range, and neighbouring
binary64 temperatures around knots. The last set also exercises equal
temperatures at knots and both table endpoints. Invalid endpoints just
outside the domain and nonfinite inputs must throw. This isolates the
constitutive reader and is not a new coupled FEM solve.

Run the default 4,096-row check with CTest label `thermal_m2`. In optional
benchmark mode, stdout reports the numerical result and fingerprint; stderr
reports the timed secant calls after validation. There are 262,144 timed
calls for each local distribution and 16,384 for the nearly full-range
distribution. For an A/B run, build the driver and link it against a
current core archive and either the current material object or the v117
material translation unit built with the exact same compiler flags.

In four reversed-order pairs per table size, every numerical stdout and
every timed output checksum matched v117 exactly. The maximum relative
oracle error at 4,096 rows was 5.81e-13 (near a knot; the gate is 3e-12),
versus 5.10e-15 for nearly full-range queries. At that size, matched median
time reductions were 74.35% in-cell, 66.52% over short spans, and 67.99%
for near-knot queries (all 4/4 wins). Nearly full-range queries showed only
1.30% paired median decrease (3/4 wins, .31614 vs .31556 s separate medians);
this does not establish a material improvement. Long intervals still walk
the intervening knots. These are isolated lookup timings, not percent
changes in FEM runtime.

See [raw observations](thermal-m2-wide-tables/) for matched Linux x86-64,
GCC 14.2 Release (`-O3 -DNDEBUG -fPIC`), one pinned Xeon Platinum 8573C logical
CPU and 768 MiB virtual-memory cap. Independent oracle and output formatting
are excluded from the interval timers. Windows execution and large-mesh
endurance were not tested by this witness.

### Rotation-equivariant tabulated-capacity FEM witness

`toxal_thermal_tabulated_storage N --oriented` solves the two-step,
piecewise-tabulated capacity case with a constant orthotropic conductivity
tensor in its principal frame, then rotates the mesh and tensor together
by a 3–4–5 rotation. The expected affine temperature uses the original
reference coordinate; wall normals give the two imposed opposite fluxes
independently of the numerical tensor. The positive transverse conductivity
eigenvalues differ, and the rotated physical tensor has a nonzero xy term.
An independent simplex storage integral and cube integral are retained.
The matched result tests rotation equivariance, not temperature-dependent
conductivity or new boundary-condition types.

A deliberately wrong tensor leaves the rotated mesh, wall fluxes and
source unchanged but forgets to rotate the conductivity. It can still
conserve integrated energy while giving an incorrect temperature field;
therefore storage balance cannot replace a spatial field oracle.

Across 48, 384, 3,072 and 24,576 tetrahedra the correctly rotated
two-step maximum nodal error decreased 1.736e-3 → 2.359e-4 → 2.069e-5
→ 1.638e-6 K. At the largest mesh the final aligned and rotated fields
differed at most by 1.637e-11 K when compared at corresponding nodes.
The deliberately unrotated tensor was wrong by 0.943 K, despite an
independently measured 3.52e-8 J global storage-to-discrete-load gap
(4.92e-8 J for the correct tensor). Opposite walls integrate to zero, so
these are global balances, not evidence of matching local wall fluxes.
Two repeats per mesh reproduced all CSV bytes. The previous default
3,072-element witness also reproduced its pinned scientific SHA-256.

See [raw oriented witness rows](thermal-m2-oriented/) for Linux Release,
GCC 14.2, one pinned Xeon Platinum 8573C logical CPU and 768 MiB virtual
memory cap. Rows 1–3 are aligned, rotated and wrong-tensor respectively.
The last CSV row records N, max terminal equivariance difference, correct
and wrong max nodal error, and correct and wrong storage-to-load gap.
These are short verification runs, not an endurance or speedup claim.

### Mixed, time-dependent boundaries on the oriented case

`toxal_thermal_tabulated_storage N --mixed-oriented` keeps the tabulated
capacity law and rigid rotation, with three distinct boundary treatments:
fixed outward Neumann flux on the left, time-varying Robin coefficient
and ambient temperature on the right, and a prescribed, time-varying
temperature on the whole bottom plane. Unspecified walls are insulated.
The affine manufactured field satisfies the Robin and Neumann laws with
opposite energy contributions. The exact bottom normal flux is zero.
Two backward-Euler steps are solved with the interior capacity option
and the independent Gauss8 energy audit.

Boundary verification recomputes the Robin energy from the solved P1
surface means and the analytic triangle area (not the assembled film
matrix). The Neumann energy must have the correct analytically known
sign and magnitude and every bottom node must match its prescribed
temperature exactly. Dirichlet energy reported by the method is the
assembled reaction, not an equilibrated wall flux; its limiting reference
is zero for this fixture. The unrotated-tensor negative control is not
expected to satisfy the spatial reference, even with the same balances.

Across 48, 384, 3,072, and 24,576 tetrahedra the correctly rotated
two-step max nodal error decreased 7.983e-4 → 1.464e-4 → 1.415e-5
→ 1.139e-6 K. At the largest mesh the aligned/rotated terminal
temperature difference was 7.333e-12 K; the wrong tensor missed the
field by 0.852 K. The correct Robin ledger agreed with independently
integrated surface power to 3.799e-14 J. The correct discrete
Dirichlet reaction magnitude fell from 1.602e-3 to 2.191e-6 J
compared to the continuum zero; the wrong tensor gave 0.183 J at
the largest mesh. Independent enthalpy-to-discrete-load balance
nevertheless stayed below 5e-8 J for both cases at that mesh.
The various ledger terms diagnose different parts of the solution.

See [raw evidence](thermal-m2-mixed-oriented/) for two bit-identical
scientific CSV runs per mesh. At 24,576 elements, the whole (16+1)^2 bottom plane has 289
prescribed temperature nodes, leaving 4,624 free scalar temperatures.
The two whole three-variant runs took 18.07 and 17.79 s with
11,416 KiB maximum process RSS, pinned to one Linux logical Xeon
CPU under a 768 MiB virtual-memory cap. This is neither a speedup
nor a long-duration result. The default 3,072-element witness still
matches its prior scientific SHA-256.

### Temperature-dependent anisotropic tensor with mixed boundaries

Run `toxal_thermal_tabulated_storage N --varying-tensor` on the Linux Release
build. This fixture exercises two consecutive backward-Euler steps of 0.25 s.
It retains the independently integrated, piecewise-linear heat-capacity law
from the previous fixture, but `K` now changes with temperature. In local
coordinates the exact field is `T = 301.2 + 3.1 x + 4 t` and
`K = diag(2 + 0.2 (T - 301.2), 5, 7)` in W/(m K). The table records this
tensor at each capacity knot, including nonzero off-diagonal entries after the
same rigid 3–4–5 rotation of the tensor and mesh.

For the manufactured backward-Euler solution, the independent volumetric
source is `(H(T_new)-H(T_old))/dt - 0.2 (3.1)^2` W/m³; the second term is
the exact divergence of `K(T) grad(T)`. The left-wall outward Neumann flux is
`3.1 k_x(T_left)`; the right-wall Robin ambient is
`T_right + 3.1 k_x(T_right)/h(t)`. Net input through these two unit-area
walls should exactly compensate the divergence term in the volume source.
The bottom plane prescribes the exact temperature but has zero analytical
normal flux. The remaining faces are insulated. The tests check independently
integrated storage and wall energy, the prescribed nodes, and rotation
equivalence. A deliberately frozen axial conductivity uses the same
temperature-dependent source and boundary evidence, isolating the dependence
on conductivity rather than its orientation.

Across 48, 384, 3,072 and 24,576 tetrahedra the rotated-field maximum
nodal errors were 7.2871e-4, 1.3275e-4, 1.3163e-5 and 1.0102e-6 K.
The largest case has 4,624 free and 289 prescribed nodes. Its aligned and
rotated fields agree within 2.11e-12 K. The Robin ledger agrees with the
independent surface integral within 4.92e-14 J, and the correct Dirichlet
reaction is at most 2.20e-6 J. Freezing the tensor instead leaves 0.2620 K
of nodal error and 0.1311 J of spurious reaction on the same mesh. Despite
that wrong solution, the independently integrated global energy defect is
below 5e-8 J in both cases: the global balance alone cannot validate this law.

[Raw scale runs](thermal-m2-varying-tensor/scale.csv) give wall time, process
peak RSS and scientific-output hashes for two executions per size. Each raw
`varying-N.csv` contains aligned, rotated, frozen and summary rows in that
order, using the storage-output column layout above. The final summary row
is: marker, N, aligned/rotated terminal-field maximum difference (K), Robin
oracle gap (J), correct Dirichlet reaction (J), frozen Dirichlet reaction (J).
This is short-run Linux verification of one affine constitutive tensor law;
it is not an endurance, performance-improvement, piecewise-orientation
interface, Windows, or commercial-solver comparison.
On the measured Xeon host, the largest complete three-case process took
15.285 s and 16.256 s; both runs peaked at 11,316 KiB RSS and produced
identical scientific output. The four pre-existing witness modes retained
byte-identical scientific stdout versus v121. Linux Release passed 643 unit
tests and 94 CTest groups. The n=4 witness also matched Release output with
ASan/UBSan on the witness translation unit (core library uninstrumented;
LeakSanitizer disabled).

### Curved-field gradient convergence with a temperature-dependent tensor

`toxal_thermal_tabulated_storage N --curved-tensor` uses the preceding
two-step mixed-boundary test, but replaces its affine temperature by
`T = 301.2 + 3.1 x + 0.8 x² + 4 t`, with `x` in material coordinates. The
different shape exercises gradient error that the affine witness cannot.
The conductive divergence is `0.2 (3.1 + 1.6 x)² + 1.6 k_x(T)`; the
left/right fluxes use the corresponding endpoint gradients. Independent
source energy uses the integrated enthalpy difference minus the difference
of those wall fluxes times the time step. The enthalpy reference splits
the unit interval at each temperature knot and integrates polynomials of
degree at most four with a three-point Gauss rule. The zero-curvature
limit is cross-checked against the exact affine antiderivative.

For the gradient metric, on each tetrahedron with local coordinates
`x_i`, let `m = sum(x_i)/4` and `v = sum((x_i-m)²)/20`. The squared
gradient error integrates exactly to the volume times the sum of
`||grad(T_h) - (3.1 + 1.6 m) axis||²` and `1.6² v`. This calculation
uses exact tetrahedral barycentric moments, not the solver capacity
quadrature. It includes all three gradient components in physical
coordinates. Report the worst of two accepted steps. The frozen control
retains the same referenced source and mixed boundary values.

To reproduce the refinement evidence on a Release build:

```sh
for n in 2 4 8 16; do
  ./build/toxal_thermal_tabulated_storage "$n" --curved-tensor
done
```

The measured runs used one pinned logical CPU. Raw outputs are in
[thermal-m2-curved-tensor](thermal-m2-curved-tensor/). Each file starts with
the three result rows in aligned, rotated, frozen order. In its last row,
`curved_tensor` is followed by the resolution, aligned/rotated terminal
field difference (K), correct/frozen gradient L2 norms, Robin oracle gap
(J), and correct/frozen Dirichlet reaction (J).

On 48, 384, 3,072 and 24,576 tetrahedra, the correct gradient norm fell
from 0.22211 to 0.11369, 0.057426 and 0.028818, consistent with first-order
P1 gradient convergence (observed slopes 0.966, 0.985 and 0.995). Since
the cube has unit volume, those values are also the volume RMS gradient
error in K/m. On the largest mesh, freezing conductivity increased it
to 0.76949 K/m, and maximum nodal error rose from 0.001555 K to 0.398435 K.
The aligned and rotated terminal nodal fields agreed within 1.71e-12 K.
The independent whole-domain energy defects stayed below 2e-8 J in both
cases, so the energy balance alone would miss the wrong gradient.

The two largest complete three-case runs took 15.604 s and 15.634 s;
maximum peak process RSS was 11,384 KiB. All four mesh sizes reproduced
scientific stdout byte-for-byte. Output from all five pre-existing witness
modes at the checked resolutions also matched v122 byte-for-byte. Linux
Release passed 643 unit tests and 95 CTest groups. These are numerical
verification and short-run resource measurements, not an endurance or
performance-improvement claim.
The coarse witness output also matched Release with ASan/UBSan on the
witness only (uninstrumented core, LeakSanitizer disabled).

### Initial sampled-storage fast-path trial and invalid-capacity guard

With interior sampling enabled, the first Picard iterate is exactly the old
field. The trial specialized the sampler at that iteration in round-to-nearest:
skip interpolation of the four zero increments, retain the same ordered
temperature interpolation and final `t + 0`, and keep the normal path on
later iterations. It did not change quadrature, the material callback
count, accumulation, convergence, or the physical audit. The comparison
linked the same Release core and witness; only the nonlinear step object
was substituted in the trial executable. Each paired run used the same
`toxal_thermal_tabulated_storage N --profile` balances and scientific gates.
Order alternated by pair. The timing sums cover all six physical steps
in the three witness variants, not just the initial Picard pass.

The unit suite separately exercises the initial iteration through the
solver entry point. It checks the regular 125 interior samples for one
tetrahedron, with equal endpoints, and verifies that zero, negative,
infinite and NaN interior-only secants throw before a result is returned.
The same material callbacks are admissible at the four nodal temperatures,
which checks that the two assembly modes do not silently substitute for
each other. Iteration-limit outcomes preserve the old field and time.

[Paired measurements](thermal-m2-first-picard-trial/paired-runs.csv) on
3,072 and 24,576 tetrahedra reproduced scientific stdout in all three
pairs per size. At 3,072 tetrahedra the baseline/trial wall-time medians
were 2.137/2.110 s and sampled-capacity medians were 1.248/1.301 s. At
24,576 tetrahedra they were 15.747/15.860 s and 9.835/10.002 s,
respectively. The hot stage was slower in five of six matched pairs;
whole-process times did not show a consistent gain. At largest size,
max RSS was 10,656 KiB baseline and 10,684 KiB trial. The trial was not
retained; production solver logic is unchanged.

### Opt-in exact mass assembly on certified affine capacity cells

The per-cell certificate is off by default. To enable it, set both
`integrate_enthalpy_capacity` and `use_certified_affine_capacity` in
`NonlinearHeatStep3DOptions` and use a material that supplies a certificate.
The tabulated reader supplies one only if the old and Picard-iterate nodal
temperature hull lies strictly inside one table interval, with a floating
point margin away from its knots. Missing, nonfinite, crossed, knot-adjacent
and out-of-range hulls do not qualify. Out-of-range samples remain subject to
the existing material-range check. A material without the callback is
rejected if the option is explicitly requested.

For one linear temperature interval, the enthalpy secant is
`(C(T_old) + C(T_iterate))/2`, which is a P1 spatial field over the
tetrahedron. Existing exact degree-three barycentric moments integrate the
four nodal secants against the two P1 basis factors of the consistent mass
matrix. Certified secants must be finite and strictly positive. For all other
cells the established 125-point Gauss5 assembly stays in use. The independent
Gauss8 storage audit, source and wall integration, constitutive conductivity
update and solver tolerances are unchanged. A custom callback must certify
the same law as its ordinary enthalpy secant.

The opt-in stage counters count cell passes over all Picard iterations,
not unique elements. `preparation_sampled_capacity_seconds` measures the
whole interior-capacity preparation stage, including the certificate
and analytical fallback decision, rather than only the surviving Gauss calls.

Run `toxal_thermal_tabulated_storage N --compare-capacity` to compare the
fields, wall reaction, independent storage audit and gradient on the same
curved mixed-boundary case. Run `--sampled-capacity` and `--hybrid-capacity`
separately at the same N for process timings and memory.
[Raw paired runs and cross-checks](thermal-m2-hybrid-capacity/) use N=8
and 16 for timing and N=4, 8 and 16 for solution comparison.

| Tetrahedra | Whole-solve wall median, sampled/hybrid | Capacity stage median, sampled/hybrid | Hybrid analytical cell passes |
| ---: | ---: | ---: | ---: |
| 3,072 | 0.6034 / 0.4305 s | 0.3753 / 0.2057 s | 23,586 / 49,152 |
| 24,576 | 4.8107 / 3.1527 s | 2.9699 / 1.3615 s | 226,464 / 393,216 |

The 24,576-tetrahedron, 4,624-free-node fixture ran 34.5% faster end to end
in median and cut the combined capacity stage by 54.2%; all four paired
runs showed a wall-time gain at each size. Maximum peak RSS at the larger
size was 11,240 KiB for both paths. Per size and per path, reproducible
scientific output was byte-identical; across the two paths it differs at
roundoff level. On the largest mesh the terminal-field maximum difference
was 8.53e-13 K, and both independently integrated whole-domain physical
balance defects were approximately 1.61e-8 J. The default N=8 witness
retained its v124 scientific SHA-256. The two new unit cases verify
forward/reverse agreement, boundary and nonfinite rejection, true
cross-knot fallback, and invalid/missing certificates.

Linux Release passed 646 unit tests and 96 CTest groups. This is a
two-step, one-thread verification and performance comparison for one
material table and mixed mesh. It does not establish a Windows,
endurance, general FEM speedup, or vendor comparison result.
The 384-tetrahedron comparison also passed AddressSanitizer and UBSan
with the changed thermal assembly, nonlinear step, tabulated material and
witness translation units instrumented, other core objects uninstrumented,
and LeakSanitizer disabled. It reproduced Release scientific output.

### Full certification and knot-crossing adaptive control

A separate unit test uses an insulated 216-tetrahedron rectangular block
(0.04 m × 0.5 m × 0.2 m) with uniform heating and the original tabulated
constitutive law. For 305→307 K, the independent heat-capacity integral costs
320 J/m³, or 1.28 J in this volume. All hybrid cell passes are certified.
For 309→312 K, the 310 K material knot splits the independent integral
into 195 and 404 J/m³, or 2.396 J total. That case exercises both paths
within the same solve: the initial Picard pass certifies the unchanged
old state, and a subsequent hull crossing forces interior sampling.

Both solutions must reproduce the uniform analytical temperature with
2e-8 K absolute tolerance and satisfy an independent Gauss8 absolute
physical storage balance limit of 1e-9 J. The test also runs the crossing
case through the adaptive entry point, checks both committed half-step
times and their summed storage, and checks that the caller's old field
is unchanged.

The curved mixed-boundary witness was also repeated at 82,944 tetrahedra
(15,000 free and 625 prescribed nodes) with the same material, time steps,
tolerances and independent energy oracle as the earlier comparison. The
hybrid executed 806,832 analytical and 520,272 sampled cell passes (counts
include Picard iterations). At this resolution the baseline/hybrid terminal
field difference was 1.137e-12 K. The hybrid maximum nodal error versus
the manufactured field was 7.669e-4 K, its RMS gradient error was
0.01923 K/m and its independent whole-domain physical balance error was
2.128e-9 J. These are separate error quantities.

`toxal_thermal_tabulated_storage 24 --compare-capacity` repeats the
scientific comparison; use `--sampled-capacity` and `--hybrid-capacity`
separately to collect timings. [Four matched runs](thermal-m2-hybrid-capacity-scale/)
alternate the order; they pin one Linux logical CPU and cap virtual memory
at 768 MiB.

The larger case took 16.765 s sampled versus 11.209 s hybrid in median
(33.1% less wall time; all four pairs improved). The capacity stage fell
from a median of 10.170 s to 4.502 s (55.7%). Maximum peak RSS was
31,292 KiB sampled and 31,280 KiB hybrid. Scientific output was
byte-identical across repeats of each path; the two paths are not claimed
to be bitwise identical. Release verification passed 647 unit tests and
96 CTest groups. This remains a two-step, single-thread benchmark for a
specific material/layout, not a long soak, Windows, or competitor result.
