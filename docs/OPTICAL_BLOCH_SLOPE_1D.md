# Fixed-index scalar optical Bloch spectral derivative

The source builds on the previously reviewed scalar lossless normal-incidence
Bloch solver. It computes the derivative of D=trace(M)/2 with respect to
x=log(lambda) while keeping declared layer thicknesses and real positive
indices fixed. It does not model material dispersion or transverse/oblique
modes. For each layer delta=2*pi*n*d/lambda, so delta'=-delta.
For the real characteristic layer matrix L, and accumulated P,
differentiate the product exactly: P'=L' P + L P'. The actual derivative
is scaled by the same positive product scale as P; it is not the derivative
of an arbitrarily normalized matrix. A propagated uncertainty diagnostic
includes elementary phase error and roundoff in both product streams.

The original dispersion entry point and its ordinary results are preserved.
The new slope call returns the original dispersion plus a signed dD/dx
whenever the value is representable and the derivative diagnostic is no
more than 1e-8 of its magnitude. A near-zero or unresolved derivative is
absent, not inferred to be zero. Large intermediate derivative/work range
failures leave ordinary dispersion available. This diagnostic is heuristic,
not interval-certified.

On a resolved propagating band, theta=acos(D) in [0,pi] and
dtheta/dx=-D'/sqrt(1-D^2); the signed folded group index of that branch is
c*d(theta/period)/domega = -lambda*(dtheta/dx)/(2*pi*period).
The sign may alternate due to folding, and is not the sign of energy flow.
Group index/phase slope are withheld in stop bands, at edge neighborhoods,
when trace uncertainty exceeds 1e-8 of the margin 1-|D|, or when the
calculation is not finite/representable. No universal slow-light claim,
unfolded band tracking, higher-dimensional mode, edge uniqueness or device
validation is implied.

The independent numerical evidence uses 90/180-digit complex characteristic
matrices and differentiation, plus centered-difference step convergence.
Run the original and slope CMake tests and the standalone
verification/bloch_slope_1d driver and oracle. Extreme contrast and large
repeated cells are numerical conditioning stresses, not proposed materials.
