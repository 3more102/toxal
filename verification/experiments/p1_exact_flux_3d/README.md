# Exact-product P1 gradient and mean flux

The existing P1 postprocessing interface returned a rounded gradient and
mean flux, but intermediate subtraction, multiplication, and sample
rounding could lose cancellation even when both requested outputs were
finite. This lane fixes the arithmetic of that existing finite model;
it does not change stationary/transient solver assembly or geometry.

The gradient uses the existing physical P1 shape gradients, centered on
the first vertex by distributing the difference inside a signed dyadic
product sum. The output gradient is rounded once. The cell material
then multiplies this rounded gradient. Constant cell materials use one
sum; spatial materials still use the four equal-weight degree-two
quadrature samples. Their mean is rounded once after exact division by
four, avoiding intermediate overflow and subnormal rounding. Binary64
products are accumulated with existing 134-limb integer arithmetic.

Examples actually reproduced using the historical parent source:
* SPD tensor diag(2^1023,1.5,1), Kxy=2^511 with gradient (2,-2^513,0):
  two separately overflowing x-products cancel, and all final flux
  components are finite. The old code rejected.
* Unit tetrahedron sheared by x2=2, nodal [0,1e308,1e308,0]:
  finite gradient (1e308,-1e308,0) rejected by old code.
* A variable material example has one sample product 2^1024 and three
  products 2. Its finite mean is correctly rounded to 2^1022. A
  subnormal average example checks rounding only after averaging.

The final output must remain finite; true overflow still rejects. The
exact binary64 accumulation requires FE_TONEAREST. Mesh geometry and
sample coordinates, material callback values, and SPD validation still
use the existing floating-point implementation. The result is exact
rounding of these finite arithmetic stages, not an exact continuum
solution, physical validation, or new material model.

Reproduce:
    bash verification/experiments/p1_exact_flux_3d/run.sh /tmp/p1-O2 O2
    bash verification/experiments/p1_exact_flux_3d/run.sh /tmp/p1-O1 O1

The independent oracle uses Python Fraction triangular substitution of
the dyadic tetrahedral geometry followed by exact rational tensor
products and Python binary64 conversion. Across 160 cases it checks
960 exact-rounded components (signed zero equivalent).

For an optional performance comparison, obtain the unmodified
`src/fem/p1_flux_3d.cpp` from parent
3021cc33df11022c67dd56206a267809451baad6 and pass its absolute path
to benchmark.sh along with the O2 output directory. That script renames
the old symbol and links it alongside the new implementation, alternating
five timing runs per mesh. The exact arithmetic costs more: observed
median wall time 1.515 vs 0.501 ms (384 cells), 12.712 vs 3.000 ms
(3072), and 137.737 vs 24.268 ms (24576); max ordinary result change
1.776e-15. These are host-specific postprocessing timings, not
universal overhead, a solver-performance result, or a speedup claim.
