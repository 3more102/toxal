# Scalar periodic optical FDTD reference

solve_optical_fdtd_1d_periodic advances E_y at spatial nodes i*dx and
G=Z0 H_z at (i+1/2)*dx. G is stored at the preceding half time step.
The domain is a periodic one-dimensional ring with positive finite,
isotropic, lossless, nonmagnetic and nondispersive relative permittivity
sampled at E nodes. This is not an open-domain, lossy, dispersive,
anisotropic, 2D or 3D Maxwell solver.

For s=c dt/dx the staggered Yee leapfrog is

    G_i^(n+1/2) = G_i^(n-1/2) - s (E_(i+1)^n - E_i^n)
    E_i^(n+1) = E_i^n - (s/epsilon_i) (G_i^(n+1/2) - G_(i-1)^(n+1/2))

Periodic indexing wraps at the end. The global Courant ratio
s/sqrt(min epsilon_r) must be strictly below one, with a small roundoff
margin; the fastest material governs. Equality is deliberately rejected.
Inputs are validated before stepping and are never mutated; zero steps
returns the starting state. Passing the result fields into another call
continues the same staggered state without reinitializing its phase.

The conserved normalized discrete modified energy is

    dx/2 sum_i [epsilon_i E_i^2 + G_i^- * (G_i^- - s (E_(i+1)-E_i))].

It is evaluated as a positive square sum for strict CFL:

    dx/2 sum_i [(G_i^- - s*(E_(i+1)-E_i)/2)^2
                + (s*(E_i+E_(i+1))/2)^2
                + (epsilon_i-s^2)*E_i^2].

It is a discrete quadratic invariant, different from instantaneous
continuum energy. Multiplication by vacuum permittivity gives energy
per transverse area in J/m² if E and scaled G have V/m units.
Initial/final diagnostics are included; repeated calls can sample
energy over time. The pure function holds two field vectors and a
coefficient vector, O(N) storage and O(N * steps) work.
Finite output updates and representable energy are required.

Uniform medium Fourier modes have the exact discrete dispersion
sin(omega dt/2) = s sin(k dx/2)/sqrt(epsilon_r).
The tests compare the native update to discrete Fourier propagation,
continuum pulse translation and an independent dense block matrix
power in a nonuniform dielectric. These are numerical verification
examples, not measurements, material validation, or physical device
certification. VTK stores G values indexed by their forward half-cell
and preceding half-time offsets; x array contains E-node locations.
