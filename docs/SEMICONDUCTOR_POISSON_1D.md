# Educational 1D equilibrium semiconductor electrostatics

New native semiconductor_poisson_1d models a nondegenerate,
isothermal, fully ionized, lossless static semiconductor with
specified net donor-minus-acceptor density N(z) on a uniform mesh.
The electron and hole populations share a single intrinsic
equilibrium electrochemical potential. The input intrinsic carrier
density, temperature, and relative permittivity are supplied
material parameters, not an internally predicted band structure.

Define thermal voltage V_T=k_B T/q and intrinsic Debye length
L_D=sqrt(epsilon V_T/(2 q n_i)). The dimensionless potential
u=phi/V_T satisfies

    -L_D^2 d²u/dx² + sinh(u) = N/(2 n_i)
    n=n_i exp(u), p=n_i exp(-u)
    rho=q(N+p-n), E=-d(phi)/dx.

Use neutral contacts u=asinh(N/(2n_i)) unless an endpoint
electrostatic potential is explicitly supplied. These are
Dirichlet electrostatic conditions, not separate quasi-Fermi levels
or drift-diffusion bias. They can model an ideal semiconductor
screening slab, or an equilibrium graded p–n junction. No oxide
gate or semiconductor/oxide interface model is implied.

A uniform second-order interior finite difference and positive
tridiagonal Newton Jacobian use fixed row scaling and a bounded
thermal-potential interval derived from the discrete maximum
principle. Residual-reducing backtracking controls strong surface
screening. The reported maximum normalized residual divides each
dimensionless interior equation by max(1,(L_D/dx)^2,|N/(2n_i)|).
When convergence is not attained in the configured iteration and
backtracking limits, the solver returns the last iterate with
converged=false. Nodal charge and face-centered electric field
permit a discrete Gauss balance check. This is an O(N) storage and
tridiagonal solve per Newton iteration, not a guaranteed iteration
count or hardware speed claim.

Input requires 3 to 1,000,001 supplied doping nodes, finite positive
length, temperature, intrinsic density and permittivity, finite
doping, finite boundary potentials, and supported |u|<=80 range.
Maximum iterations and backtracks are bounded at 10,000 and 1,024.
Nonfinite/unrepresentable numeric results are rejected. The
Boltzmann approximation is valid only in a nondegenerate material
regime; the numerical range is not a claim of physical validity,
particularly for strong-screening stress inputs.

No drift or diffusion currents, carrier continuity under bias,
recombination/generation transport, bandgap narrowing, Fermi-Dirac
degeneracy, incomplete ionization, quantum confinement, oxide,
trap/interface physics, tunneling, device measurements, fabrication
or TCAD signoff are included.

## Adaptive continuation for difficult equilibrium problems

The independent `solve_semiconductor_poisson_continuation_1d(problem,
options)` function uses the existing damped Newton finite-difference
solver with warm starts. The direct solver remains available unchanged.
This is a mathematical homotopy, not a physical transient or applied bias
sweep. Let d=N/(2*n_i) and lambda range from zero to one. Each stage uses
d_lambda=sinh(lambda*asinh(d)); prescribed electrostatic Dirichlet
potential is lambda times its target value. Unspecified contacts remain
locally charge-neutral throughout. The zero stage is exactly intrinsic,
zero potential, and the full stage uses the **original** target inputs
rather than reconstructing them through hyperbolic functions.

Start from the last accepted stage's potential, impose the next stage's
boundary conditions, and constrain the warm start to its discrete
maximum-principle interval. If damped Newton passes the existing scaled
residual criterion, increase the fraction step by the declared growth
factor; otherwise discard the failed field and halve the step. There are
explicit local Newton/backtracking bounds, total Newton iteration budget,
stage-attempt cap and minimum step. The original target is validated
before even the zero stage. A partial return clearly records
`reached_fraction`, `converged=false`, stop reason and the last
**accepted intermediate** solution. It must not be used as a solved
full-target field. Each attempted stage records fraction, residual,
acceptance and actual Newton/backtracking work; rejected-stage fields
are not returned as successful solutions.

Use continuation when the direct Newton method encounters difficult
initial profiles or local line-search limits. It may expend more total
Newton work than a successful direct solve and is not guaranteed to
converge for every input or budget. The original equilibrium Boltzmann
model assumptions and numerical range restrictions remain unchanged.
No currents, transport, separate quasi-Fermi populations, physical
bias, material validation or device certification are introduced.
