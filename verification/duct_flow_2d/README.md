# Fully developed duct flow

The native C++ API in `toxal/physics/duct_flow_2d.hpp` takes a straight duct's
conforming triangular cross-section in metres, constant dynamic viscosity μ
(Pa s), signed pressure drop G per metre and P1 or P2 order. For a stationary
incompressible Newtonian fluid with purely axial velocity u(x,y), advection
vanishes. Axial momentum reduces to −μ Δu = G with zero velocity on every
boundary edge. Specify one connected duct per solve. This model does not
predict whether laminar flow is stable or resolve inlet and exit effects.

## Reproduction

Run from the source root with a Release build in build on Linux.

```sh
set -e
v=verification/duct_flow_2d
for case in rectangles triangle; do
  c++ -std=c++20 -O3 -Iinclude "$v/$case.cpp" build/libtoxal_core.a -pthread -o "build/$case"
  "build/$case" > "build/$case.csv"
done
python3 "$v/audit.py" < build/rectangles.csv > build/summary.csv
```

The tracked CSVs are compact reference results from GCC 14 on Linux. Compare
numerical tolerances across platforms, as iteration counts can differ. The
checksum manifest covers the two tracked tables. No external solver was used.

## Independent targets

* Rectangles of width W and height H. Subtract the parallel-plate parabola
  G y(H−y)/(2μ) and cancel its side traces with a harmonic sine series.
  Integrating gives Q = G W H³/(12μ) times
  [1 − (192 H/(π⁵ W)) Σ tanh(nπW/(2H))/n⁵] for odd positive n.
  Truncating after 1023 bounds the omitted series by 1/(4 × 1023⁴).
  H = 1 mm, μ = 0.001 Pa s, G = 100 Pa/m. There are 112 aspect ratios
  from 1 to 14.875, three wall clustering weights, ten resolutions, two
  orders and three CG preconditioners. These 20,160 configurations share
  one analytical family. The audit checks completeness, solver agreement,
  refinement from 10 to 20, volumetric flow and power
  balance. Coarse P1 rate errors reach 38.4%. At 20 subdivisions the
  maximum relative rate error is 2.675% for P1 and 0.147% for P2.
* Unit equilateral triangle, G = μ = 1. The exact profile is
  3 λ₀ λ₁ λ₂/4 in barycentric coordinates. Its Laplacian is −1 and its
  integral is area/80. The ten runs check L2 and energy convergence
  using uniform triangular refinement. Final observed L2 orders are
  1.9995 and 3.0000 with energy orders 0.9996 and 2.0000.

The error in the viscosity-weighted gradient norm is the square root of
G Q_exact − 2 G Q_h + D_h, using the weak equation tested with u_h.
D_h = integral of μ |grad u_h|² is independently integrated. The power
imbalance is |G Q_h − D_h| / (G Q_h). A small power imbalance is compatible
with a large discretization error.
