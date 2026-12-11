# Dynamic P1 capacity integration: lower-triangle experiment

The v151 adaptive material profile showed repeated temporal material assembly
despite reuse of the complete step system operators. In the endpoint assembly
loop, the old implementation accumulates all 16 terms of each P1 4×4 local
mass matrix and then overwrites the upper six entries from the lower triangle.

The initial trial restricts the quadrature loop to the ten authoritative terms in both
the capacity-only and combined capacity/conductivity routes. The required lower
term multiplication and accumulation orders, callback invocations and
validation, copying of the lower terms into the upper triangle, and CSR
insertion order are unchanged. It does not cache or reclassify material
callbacks and does not change the static material or stiffness assembly.

Tests use independent Linux Release GCC 14.2 builds of v151 and the trial,
with an identical adaptive executable and an actual native 3D solve. CPU 8
on a Xeon Platinum 8573C, 1 GiB virtual address limit, fresh process per
measurement, no concurrent build or test during the paired timings. The
first letter in the route labels denotes conductivity and the second
capacity; s/d is spatial/time callback. A spatially heterogeneous tensor,
mixed boundaries and an analytic temperature and heat ledger are unchanged
through the matched runs. Run four adjacent pairs per dynamic route at
196,608 tetrahedra with alternating order, one static control pair, and one
pair per dynamic route at 663,552 tetrahedra. Single pairs are checks, not
repeatability evidence. Time includes the common independent checking callback.

## Decision: preserve the original kernel

| Candidate | 196,608: capacity only (median paired) | 196,608: both callbacks (median paired) | 663,552: capacity only (one pair) | 663,552: both callbacks (one pair) |
|---|---:|---:|---:|---:|
| Both branches | +3.89% | +0.63% | +5.75% | −4.68% |
| Capacity-only branch | +2.87% | +0.03% | −0.54% | −5.78% |

Positive means less time than v151. In the narrowed trial the capacity-only
branch was faster in three of four moderate-size pairs but slower by 18.20%
in the remaining pair; no values are discarded. The larger co-varying-route
control also moved even with its loop untouched in the narrowed trial.
These measurements do not establish a robust gain. The lower-triangle code
is not retained. Timings are end-to-end for the probe; the explanation that
the compiler may generate better code for fixed-width loops is a hypothesis,
not a measured result.

All 22 paired result rows matched byte-for-byte within each pair, including
the field digest, numerical errors, callback counts and operator-build counts.
Both candidates also preserved six independent witness outputs: variable
space-time conductivity with two negative controls, ordinary and rounded
time variable storage, and negative end capacity. The last negative retains
the previous correct field and never publishes the invalid endpoint.

Reproduce either trial from v151: in `evaluate_time_dependent_materials`,
before the existing symmetric-copy pass, change the inner quadrature
accumulation loop bound from `j < 4` to `j <= i`. In the narrow trial do this
only in the branch with no time-dependent conductivity; in the broader
trial do it in both accumulation branches. Do not change the CSR insertion
loop. Build both Release versions and run
`(ulimit -v 1048576; taskset -c 8 ./build/toxal_adaptive_material_routes 32 sd)`
in alternating order, with `dd` for the combined route and grid 48 for the
larger case. Use an available core in place of 8. The paired CSV includes
raw elapsed seconds and Linux peak RSS. This is not a Windows, endurance
or commercial benchmark.
