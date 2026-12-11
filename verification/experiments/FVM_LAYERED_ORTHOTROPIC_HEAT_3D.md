# Layered orthotropic finite-volume heat verification

A steady three-dimensional, source-free conduction case on a
1 m × 0.7 m × 1.3 m box. The material join is aligned with a face
at x = 0.37 m. The Cartesian conductivity tensors have diagonals
(0.5, 2, 7) and (10, 5, 1) W/(m K). Each axis has unequal cell widths.

Prescribe the x-low temperature and x-high convection with a film
coefficient of 4 W/(m² K). The reference x-directed flux density is
\(q_x=20/(0.37/0.5+0.63/10+1/4)\) W/m², and the temperature is

\[
T=310-q_x[\min(x,0.37)/0.5+\max(x-0.37,0)/10]+2y-3z.
\]

The Robin ambient is \(T(1,y,z)-q_x/4\). The other four walls use the
outward flux of the exact field: \(\pm 2 k_{yy}(x)\) and
\(\mp 3 k_{zz}(x)\), with the positive sign of the derivative term
at the low face. The tangential flux density changes across the
material join; the normal flux remains continuous.

The witness compares each computed cell center and each signed
face rate against the independent formula, verifies total heat
leaving the film and checks global and per-cell conservation.
The steady test does not model a finite interfacial contact
resistance or arbitrary rotated conductivity tensors.

With `TOXAL_BUILD_TESTS=ON`, run
`ctest --test-dir <build> -R '^toxal_fvm_layered_orthotropic_heat_3d_' -V`.
The executable accepts an even dimension (4–112) and one of
`mg`, `ic0`, or `capped`. The capped test forces one iteration
and requires that no face-rate fields are published. Healthy
output columns are mode, dimension, cell count, solve seconds,
iterations, residual norm, max temperature error (K), max
x/y/z face-rate errors (W), film power (W), signed global
defect (W) and max cell defect (W).
