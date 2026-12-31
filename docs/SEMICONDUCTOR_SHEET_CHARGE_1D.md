# Fixed sheet charge and discrete interface neutrality in 1D

This extends the educational steady bipolar SG drift-diffusion solver
with signed, explicitly declared *fixed* areal sheet charge at an
interior node of its uniform mesh. The mesh node is the interface
control-volume center; there is one continuous potential unknown, a
common homogeneous permittivity/material, and no kinetic interface
state, band offset, heterojunction, material-permittivity jump or
off-grid sheet interpolation. Positive and negative charge permitted.

A sheet sigma_i in C/m² enters the fixed Poisson source at node i as
sigma_i/(q dx) added to its net doping. This is the node-centered
finite-volume representation of a delta sheet; it does not create an
independent mobile carrier population. Underlying native SG continuity,
constant material coefficients, Boltzmann carrier relation and neutral
Ohmic endpoints remain the original model. Endpoint sheets and duplicate
node identifiers are rejected, and zero sheets are allowed to audit
an explicitly declared interface without fixed sheet charge.

Independently reconstruct each original bulk control-volume charge
from the returned carriers and *original* net doping, with endpoint
half weights. Add the declared fixed sheets separately. The global
charge ledger is Q_left+Q_right+Q_bulk+Q_sheet. At a declared interface:

    D_right - D_left = Q_bulk_cell + sigma_i

where D=epsilon E has +x sign. Report left/right displacement, bulk
cell charge, sheet, jump defect and normalized residual. Each region
excluding the interface node's own control volume also has its own
bulk and sheet sums (left prefix/right suffix independently), and
Gauss ledger:

    left terminal charge + left region charge - D_left = 0
    right terminal charge + right region charge + D_right = 0.

Both carrier-current jumps are checked against their opposing
Scharfetter-Gummel flux scales, accounting for cancellation near
equilibrium rather than dividing by zero current. Contact neutrality
is checked separately with a local carrier/doping scale. Only for equal
contact biases is equilibrium mass action checked through
abs(log(n/ni)+log(p/ni)); the native global equilibrium current is zero.
No forced neutrality or equilibrium mass-action constraint is imposed
in the interior of a non-equilibrium biased system.

The independently reconstructed audit gates the returned target; an
unconverged native solve or a failed audit provides no qualified
transport field. Numerical scales include intrinsic density and absolute
charge contributions; they are not physical tolerances. The audit-gate
threshold is max(32*requested relative solver tolerance,128*double eps)
to accommodate output rounding and separately reconstructed budgets.

Example:
```cpp
std::vector<toxal::physics::SemiconductorFixedSheetCharge1D> sheets{
    {middle_node, 1e-8}};
auto result=toxal::physics::solve_semiconductor_drift_diffusion_sheet_charge_1d(
    problem,sheets);
if (!result.audit_passed) { /* reject target evidence */ }
```

Independent reduced and full three-log sparse reference solves verify
the finite-volume model, and a small-signal intrinsic equilibrium
sheet is compared to the analytical linearized continuum solution.
An exact cancelling bulk-sheet test isolates the separate fixed
sources. These are ideal mathematical semiconductor structures, not
device design or manufactured validation, no claim of physical
nondegeneracy or production TCAD.
