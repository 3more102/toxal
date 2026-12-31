# Reproducing adaptive equilibrium continuation

Build the native core and registered continuation test executable. Link
`verification/experiments/verify_semiconductor_continuation_1d.cpp` against
that core and run with an existing output directory. Its row-level CSV
files include original doping and direct/full-or-partial continuation fields,
carrier densities, charges, edge electric field, total work and individual
attempted-stage records. The independent Python companion builds its own
sparse tridiagonal Newton linearization and reference solution (never warm
started from the native field), evaluates the exact intrinsic screening
solution and a manufactured sinusoidal potential, and solves graded and
oscillatory smooth continuum BVPs with SciPy collocation. It independently
checks stage progression, accepted-state residual, budgets, carrier
identities and discrete Gauss closure against the row residual/roundoff
bound. The additional conditioning script obtains extremal eigenvalues
of the unscaled positive tridiagonal Jacobian independently using SciPy.
Its condition numbers are mathematical sensitivity diagnostics only.

Stress cases use deliberately strong **synthetic** thermal potential and
doping amplitudes (not validated semiconductor operating points), coarse
and finer grids, and constrained line-search budgets. The target may be
outside where a real nondegenerate approximation is appropriate; this
does not extend model validity. Compare equal global Newton budgets and
the same local backtracking caps. The robust continuation may cost more
iterations than successful direct solves. Separate budget controls force
explicit partial returns. Analytic and continuum BVP mesh studies measure
discretization error separately from nonlinear convergence. No physical
device data or qualification is implied.
