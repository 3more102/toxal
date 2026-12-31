# Coupled electrothermal reduced trial discrete certificate

This new optional checker complements (does not change) the paired
electrothermal reduced basis predictor. Its input is the actual trial
voltage and temperature-rise field, independent of the predictor's
claimed status/residual. The declared model is the one-way stationary
P1 coupled DC→Joule heat problem on a common anchored tetra mesh, with
rounded affine cell properties and rounded electrical Dirichlet values
returned by the existing native make_affine_electrothermal_problem_3d.
No temperature feedback, optical source, remeshing, contact or full
continuum certification. Not a device or a physical measurement.

For electrical stiffness A, fixed-boundary error e=V−Vhat, free residual
rE=(A Vhat)_free. For thermal stiffness B and trial direct Joule load
P1(Vhat), free residual rT=(B That−base−P1(Vhat))_free. Both are
independently reassembled using outward rounded intervals for exact-real
geometry and P1 gradients. An anchored positive graph supplies
coercivity estimates alphaE<=lambda_min(A_free), alphaT<=lambda_min(B_free).
For each tetra, weighted local gradient energy dominates all six
edge differences with coefficient sigma*volume/sum(edge length²) (or
thermal conductivity). Shortest anchored resistance forests and
path-congestion estimate produce lower Euclidean eigenvalue bounds.
This interval/graph technique is reused from the separate thermal-only
certificate; the new result is coupled electrical-to-thermal error
propagation, not a new interval primitive.

Electrical discrete bounds:
`||e||_2 <= rhoE/alphaE`,
`||e||_A <= rhoE/sqrt(alphaE)` where rhoE is an outward residual norm.
For cell integrated Joule powers J(V)=sigma*volume*|grad V|²,
weighted Cauchy-Schwarz gives
`sum_cells |J(V)-J(Vhat)| <= 2 sqrt(P_hat) ||e||_A + ||e||_A²`,
where P_hat=sum cell trial Joule power. Exact P1 cell load distributes
delta J/4 to each of four vertices; the l2 norm of that local load is
|delta J|/2, and restriction to thermal free nodes does not increase it.
Therefore a coupled free thermal load-discrepancy bound gamma is half
the above cell L1 bound. Final temperature error is
`||T−That||_2 <= (rhoT+gamma)/alphaT`,
`||T−That||_B <= (rhoT+gamma)/sqrt(alphaT)`.
Every scalar operation in these upper/lower calculations is enclosed;
a zero trial is handled without artificial positive floor. The gate
requires BOTH user-supplied positive L2 tolerances. It is independent
of the reduced predictor residual acceptance. Explicit Unavailable,
no numerical bounds on unsupported arithmetic, nonfinite/unrepresentable
intervals or disconnected unanchored graph. Malformed inputs or wrong
exact Dirichlet anchors reject.

This is a conservative certificate of the mathematically defined
exact-real discrete P1 state under supported IEEE binary64 nearest
rounding and gradual underflow, not a guarantee about a separately
rounded full native solver result. Unsafe fast-math builds / non-nearest
rounding fail closed. No continuum, device, real material, physical
measurement, or generalized nonlinear coupled certificate. Strong
graph bounds can be loose and get more conservative as mesh expands;
no automatic fallback, basis improvement or speed guarantee.
The independent checker adds full-mesh work, distinct from online
reduced solve cost.

The dedicated study uses actual low/high rank native reduced predictions,
dark controls, and wrong-voltage trials with an independently solved
thermal field. Independent SciPy full FEM verifies coupled state and
energy/residual/load bounds. Exact rational input reconstruction and
positive LDL checks on the smallest mesh independently verify strict
inequalities without a floating tolerance. Wrong-voltage controls
demonstrate thermal-only residual can be misleading.
