# Periodic transient passive scalar transport

Native conservative finite-volume time integration of
dc/dt + d(a c - D dc/dx)/dx = 0 on a 1D periodic uniform grid,
with prescribed constant velocity, positive constant diffusivity,
and normalized initial concentrations in [0,1]. Boundaries wrap exactly once.
This is a scalar transport component, not a flow/pressure/momentum
or turbulence solver.

Two spatial fluxes (upwind and exponential fitting) and two time
integrators (Forward Euler and SSPRK2) are supported. For the shared right
face F_i=L c_i - R c_(i+1), L,R>=0, L-R=a, both time schemes preserve a
convex update under the combined physical CFL
dt (L+R)/h <= 1. This includes the diffusive restriction, not merely
advective CFL. Exponential fitting evaluates the smaller coefficient with
exp(-Pe)/(-expm1(-Pe)), avoiding positive-exponential overflow.

The solver partitions the requested duration into equal steps with CFL
at or below the user cap; it refuses rather than exceeds either the
step budget or the stage-cell-update budget. SSPRK2 has two stage updates
per cell per step. Resource maxima are 1,000,000 cells, 1,000,000 steps,
and 100,000,000 stage-cell-updates; at least three periodic cells are required.

Each face flux is actually evaluated from the current field (and the
Euler stage for SSPRK2), and its time integral is stored once. The
returned signed face transport, global mass drift, and maximum local
conservation defect are independently computable from the initial/final
rounded fields and returned integral ledger, not enforced artificial
zeros. The explicit method is bounded under the CFL assumption; it has
ordinary floating-point roundoff and finite spatial/time discretization
error. Extremely small results may round to zero; outputs outside the
working range are rejected. There is no physical or laboratory
certification.

CMake aggregate tests include constant fields, signed pulse balances,
velocity reversal, time order, and invalid budgets/input. The independent
Python CTest oracle diagonalizes the periodic discrete operator via the
DFT, propagates each Fourier coefficient for the actual number of steps,
and independently integrates its face transport. It also compares fixed
spatial-grid time refinement against the exact semidiscrete Fourier
exponential to measure first-order Euler and second-order SSPRK2
convergence. The oracle emits input/output, CSV metrics and summary JSON.
