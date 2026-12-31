# Exact-real discrete coupled linear functional certificate

Let A and B denote the positive anchored free electrical and thermal
P1 operators, and Vhat and That be any finite primal trials satisfying
the exact rounded constrained values. The existing coupled state certificate
supplies voltage Euclidean/energy and thermal Euclidean upper error bounds.

For a declared dimensionless signed weight vector w, the exact scalar
quantity is J=w^T T, where T is temperature rise; it is not a peak
temperature search or a nonlinear functional. Let z and y be any finite,
homogeneous-constraint approximate duals. With eV=V-Vhat, eT=T-That,
rE=A Vhat (including the actual lift), rT=B That-f(Vhat), and
rZ=B z-w (free rows), one has
J-Jhat = -z^T rT + z^T (f(V)-f(Vhat)) - rZ^T eT.

For cell C, let a_C be the mean of z at its four vertices;
weighted integrated Joule load gives exactly
z^T delta f = sum_C a_C sigma_C vol_C
[2 grad(Vhat)·grad(eV)+|grad(eV)|²].
The linear part is L^T eV, where L is the assembled nodal vector
2 a_C sigma_C vol_C grad(Vhat)·grad(N_i). With rY=A y-L,
L^T eV = -y^T rE - rY^T eV. Thus the two-dual corrected center is
Jhat-z^T rT-y^T rE, with residual remainder no larger than
||rZ|| ||eT|| + ||rY|| ||eV|| + max_C |a_C| ||eV||_A².
This removes the first-order electrical Joule uncertainty where a good
electrical dual is available. The quadratic remainder is still present.
A one-dual bound instead uses weighted Cauchy
2 sqrt(sum_C a_C² P_hat,C) ||eV||_A plus the same quadratic remainder.

The implementation outward-encloses all dot products, gradients, cell
volumes, loads, residuals and sums using the existing interval arithmetic
from the coupled state certificate. It intersects the two-dual enclosure,
one-dual enclosure and naive state-norm enclosure. Every interval must
contain the exact discrete J independently; an empty intersection or
unavailable arithmetic yields no objective bound. Tolerance refers to
the reported representable midpoint and outward-enclosed radius, not
to the original trial value. The optional native dual builder uses two
actual P1 diffusion solves; its results are not trusted by the verifier.
Arbitrary poor duals may leave a conservative wide interval. The audit
does not differentiate, certify, or otherwise model temperature-dependent
feedback or continuum discretization error; exact-real discrete meaning is
conditional on the supported IEEE binary64 outward arithmetic environment.
No hardware or physical performance claims. Costs include a full coupled
state audit, a second full interval matrix-action pass and the optional
two full sparse dual solves.
