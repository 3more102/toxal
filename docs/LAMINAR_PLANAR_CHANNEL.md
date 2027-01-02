# Fully developed planar laminar channel flow

A separate native momentum-equation building block for steady, incompressible,
fully developed **Newtonian** planar Couette/Poiseuille flow, with uniform
cross-stream cells, explicit pressure gradient dp/dx, signed parallel wall
velocities at y=0,H and positive dynamic viscosity in each cell. Piecewise
constant viscosity may jump; velocity and shear are continuous at each
internal face. It does not solve the full nonlinear Navier–Stokes equations,
pressure, turbulence, entrance effects, free surfaces or arbitrary geometry.

The reduced cross-stream equation is d(tau)/dy=dp/dx, tau=mu du/dy, where
the supplied pressure gradient is signed (negative drives positive flow).
Integrate this exactly per cell. Express the wall velocity condition in
terms of cell resistance R=dy/mu and its first moment; use prefix/suffix
resistances and their mean normalized y/H to reconstruct velocity.
The pressure contribution is a product of the two resistance fractions
and a nonnegative mean-coordinate separation, which avoids subtracting
nearly equal accumulated first moments close to a wall. Cell center,
shared face velocity and signed face shear are reconstructed separately.
Exact integration of each quadratic uses its two face and center values
to obtain a cell-average velocity. The output volume flow per unit span
is the integral of represented cell average values. Per-cell and global
momentum defects are computed from the published face shear values and
imposed pressure gradient, not assumed zero.

Constant viscosity yields the analytical parabola plus linear Couette
motion, resolved exactly to working arithmetic within this model. For
smooth variable viscosity represented at cell midpoints, the model is a
piecewise constant approximation: refinement is required. The five native
tests cover mixed Couette/Poiseuille at several resolutions, layered Couette
velocity/shear, mirrored material and wall orientation, convergence of
midpoint samples for mu(y)=1+y, and malformed inputs. The independent
Fraction oracle integrates piecewise-quadratic solutions from a separate
wall-stress formula and checks all center/average/face/shear/flow and
momentum outputs. Errors are scaled by each case's characteristic output
range; no universal relative accuracy near zero is claimed. Positive
viscosity, finite data, up to one million cells, and representable working
arithmetic are required; IEEE binary64 underflow may round to zero.

The verification data are synthetic mathematical cases. This is not
laboratory flow validation or an industrial fluid simulation certification.
