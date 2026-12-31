# Optional bounded partial marking for localized electrothermal refinement

The stationary one-way shared-mesh electrical-to-thermal adaptive solver
normally forms the union of independent Dörfler prefixes for fields that
miss their individual indicator targets. Exact native conforming closure
counts gate the node and element budget. With default options the old
full-union budget-stop behavior is preserved.

When `allow_budget_limited_marking` is true and the full requested
closure exceeds either budget, rank only the requested union by the sum
of each failing field's squared indicator fraction (eta_i/eta_total)^2.
Tie-break by ascending element index. Try each candidate in this order,
using the exact native closure preflight on the proposed cumulative set.
Keep an addition only if both node and element caps permit it. No
monotonic closure assumption or approximate per-cell edge count is made;
the greedy result is not an optimal subset. The number of additional
preflights is bounded by `maximum_budget_probes` (1..4096).

Cycles separately retain requested union size and full closure counts,
actual accepted mark count/closure if refinement occurs, budget-limited
and exhausted flags, number of probes, and actual accepted squared
indicator fractions for both fields. The old independent field-mark
counts/fractions still describe the full requested Dörfler proposal.
If no candidates are accepted, there is no child allocation; a
`BudgetSearchLimit` stop distinguishes probe exhaustion from the
fully examined requested set with no acceptable addition. For an
unrefined stop the proposed counts still describe the rejected full
proposal. Partial refinement is allowed to cover less than theta and
does not set joint convergence: both indicators must be recomputed on
the accepted mesh and independently meet their original targets.
Source/parent-volume conservation and fresh Joule recomputation are
unchanged.

Example:
```cpp
toxal::physics::AdaptiveStationaryElectrothermalOptions3D settings;
settings.allow_budget_limited_marking = true;
settings.maximum_budget_probes = 128;
settings.maximum_elements = 1200;
auto result = toxal::physics::solve_adaptive_stationary_electrothermal_3d(
    problem, settings);
```

The verification fixture uses fitted thin low-conductivity electrical and
thermal layers in a unit mathematical domain. A localized electrical
source produces piecewise-quadratic voltage, and the resulting Joule
source and localized base heat yield piecewise-quartic temperature.
Exact piecewise fields set the boundary traces. Independent sparse
assembly, analytical volume-integrated errors, exact closure topology
and parent-source conservation are compared. Partial marking uses more
of a limited budget and concentrates cells in the thin layer, but is not
always more accurate than full-union stop or uniform refinement. Extra
preflights cost CPU time and no mesh-quality, error certification,
universal adaptive efficiency, physical-device or manufacturing claim
is made.
