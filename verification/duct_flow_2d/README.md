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

## Prescribed flow and wall shear

For fixed Newtonian viscosity and geometry the solution scales linearly
with signed pressure drop. Prepare one FEM response to G = 1 Pa/m.
Then set G = Q_target / Q(1), multiply all velocities and shear stresses by
G and the integrated dissipation by G². The returned pressure work is
G Q_target. Solver tolerances apply to the unit solve. Very small sections
may require setting the absolute tolerance to zero.

```cpp
const toxal::physics::DuctRateModel2D model(mesh, 0.001);
const auto forward = model.at_flow_rate(1.e-9);
const auto reverse = model.at_flow_rate(-2.e-9);
```

The mean axial stress exerted on a straight edge by the fluid equals
−μ ∇u · n at its midpoint because the P1/P2 gradient is constant or affine.
Here n points out of the fluid, including into holes. Each query returns
canonical edge IDs, lengths, signed stresses, total wall drag per metre
and its discrepancy from G times mesh area. This gradient estimate needs
refinement even when the discrete power balance is excellent.

### Annulus validation

Inner radius a = 0.1 to 0.8 mm, outer radius b = 1 mm, μ = 0.001 Pa s.
For H = (b²−a²)/log(b/a), the exact velocity is
G [b²−r²−H log(b/r)]/(4μ). Radial integration gives
Q = π G (b²−a²)(b²+a²−H)/(8μ). The exact inner and outer tractions
are G (H/a−2a)/4 and G (2b−H/b)/4 respectively. Errors include the
polygon approximation with 8n sectors and n radial cells. The two
triangles per sector cell have opposite vertex ordering.

The 128 models combine eight radius ratios, four grids, two element
orders and plain or Jacobi CG. The 1,024 queries include eight signed
rates per model. Each recovered drop is checked by a fresh forward solve.
These checks and timing repetitions do not count as additional cases.
The raw CSV contains initial and final unit-solve residuals. The CG API
does not expose an iteration history. Peak RSS is process cumulative on
Linux. Setup time repeats on each row of a model and counts once.

At n = 16 the maximum pressure errors were 0.781% (P1) and 0.087% (P2).
The maximum inner-wall stress errors were 23.4% and 3.38%, respectively.
At n = 2 the P1 pressure error reached 52.8%. Use refinement studies
before drawing conclusions about wall loads. All rows passed the audit
below, including rate recovery and power imbalance below 1e−9. The audit
checks convergence of the worst errors across each refinement level.

The separate reuse benchmark runs the same eight targets on a 1 mm
square, 16 by 16 grid, P2 Jacobi CG. Eight paired timings alternate order
and include model preparation. Median wall times were 120.50 ms rebuilding
for each target and 18.93 ms preparing once (6.36× ratio of medians).
All returned fields matched exactly in every pair. Timings on a shared
Linux x86-64 runner are noisy and do not establish a portable speedup.

### Reproduction and provenance

GCC 14.2.0, C++20, O3. The release harness used targeted compilation of
the FEM and duct sources with the Release linear algebra objects. Solver
source commit `8bf13bd5360f8800800875a13bef56c371104ca1` locally and
`d1e76f6731691ce29ae4cd0bf71442feed5d82f9` on GitHub share tree
`890b732aee05f491a719486d34fcf903fa6b9407`. SHA-256 digests in
`SHA256SUMS` include the source, API, tests, harnesses and raw data.
From the repository root with the full Release library built, run

```sh
set -e
v=verification/duct_flow_2d
(cd "$v" && sha256sum -c SHA256SUMS)
for case in annulus reuse; do
  c++ -std=c++20 -O3 -Iinclude "$v/$case.cpp" build/libtoxal_core.a -pthread -o "build/$case"
done
build/annulus "$(git rev-parse HEAD)" > build/annulus.csv
python3 "$v/audit_annulus.py" < build/annulus.csv > build/annulus_summary.csv
build/reuse > build/reuse.csv
cmake --install build --prefix "$PWD/build/sdk-stage"
mv build/sdk-stage "build/relocated package"
cmake -S "$v" -B build/consumer -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$PWD/build/relocated package"
cmake --build build/consumer
ctest --test-dir build/consumer --output-on-failure
```

The ten focused duct tests and all annulus rows also passed with address
and undefined behavior sanitizers on the duct translation unit and test
drivers, linked against uninstrumented Release dependencies. LeakSanitizer
could not run in the traced environment. The completed runs used
`ASAN_OPTIONS=detect_leaks=0` and `-fsanitize=address,undefined
-fno-sanitize-recover=all -fno-omit-frame-pointer -O1 -g`. The auditor
rejected four mutations covering truncation, duplicate ID, nonfinite
shear and altered reference pressure.

The external CMake consumer passed after relocating a Linux Release SDK
to a prefix containing a space. This focused SDK test built the runner
and duct object locally and reused the remaining Release core objects
from the baseline build. Examples were disabled. The commands above
also work with an independently rebuilt SDK.
