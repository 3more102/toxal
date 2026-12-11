# BiCGSTAB: certify the final permitted iterate

BiCGSTAB normally uses a recursive residual to avoid an extra sparse
matrix-vector product every iteration. A stored binary64 iterate can
differ from that recurrence after a rounded correction. The last
permitted iterate now always evaluates the physical residual `b - A*x`
before reporting success or reaching the iteration cap. A true residual
strictly above the configured threshold remains a failure. On a capped
solve this can add one CSR matvec; ordinary intermediate iterations are
unchanged. Explicit breakdown exits remain separate.

## Reproduced regression

Use the nonsymmetric matrix [[4, 1], [−2, 3]], initial vector
`(2^50, 2^50)`, absolute tolerance 1/8, no relative tolerance, and a
one-iteration cap. With the first RHS perturbation (+1, +1) from the
initial product, the old implementation returned a recursive norm
0.2286647802 whereas the explicit norm of the returned vector is 1.
The new implementation reports 1 and does not converge.

For perturbation (+3, +2), the stored solution is exactly
`(2^50 + 1/2, 2^50 + 1)` and exactly satisfies the two independently
expanded equations. The old iteration-limited path returned
nonconvergence (recursive norm 0.5265026497); the new path reports
true convergence and zero residual after that same one iteration.

## Manufactured nonsymmetric PDE witness

On the unit square with homogeneous Dirichlet boundaries, the hand-built
centered finite-difference discretization of
`−0.7 Δu + 3 ∂u/∂x = f` uses `u = sin(πx) sin(2πy)`. The forcing is
computed from the continuous derivatives, not by multiplying the chosen
grid values by the matrix. A separate stencil evaluates the physical
residual after normal convergence and after a forced three-iteration cap.
This exercises the public BiCGSTAB API; it is not a new production CFD or
transport module.

| Grid intervals per direction | Interior DOF | Discrete L2 error | Observed order |
| ---: | ---: | ---: | ---: |
| 32 | 961 | 1.35053e−3 | — |
| 64 | 3,969 | 3.37241e−4 | 2.00168 |
| 128 | 16,129 | 8.42858e−5 | 2.00042 |

All three Jacobi-preconditioned PDE solves passed the independent normal
residual gate; all three forced-cap runs were rejected and the reported
norm matched the independent explicit stencil within rounding tolerance.
See [raw evidence](advection.csv).

## Run and results

Configure a Linux Release build with tests enabled; CTest target
`toxal_bicgstab_advection_diffusion` runs the manufactured witness.
The targeted baseline failed both new regression cases; the patched
build passed 547 core tests and all 18 configured CTest groups.
All 11 focused tests passed under combined ASan/UBSan (leak checks
disabled) and under a separate native build with FP contraction enabled.
No new timing or peak-memory claim is made for the residual change.
