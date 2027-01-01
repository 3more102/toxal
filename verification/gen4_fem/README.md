# Five analytical P1 diffusion benchmarks

The test solves -div(k grad u) = f on a dimensionless unit square using
the native Toxal P1 triangular FEM with Jacobi CG. Closed-form fields
supply independent references at cell centroids. This measures centroid
RMS on equal-area triangles, not the continuous L2 norm or hardware accuracy.

| Case | Data | Exact field |
|---|---|---|
| Heated plate | Unit k, zero perimeter, f = 2π² sin(πx) sin(πy) | sin(πx) sin(πy) |
| Electrostatic potential | Unit k, sin(πx) on top, zero elsewhere | sin(πx) sinh(πy) / sinh(π) |
| Composite wall | k jumps from 1 to 10 at x=0.5, ends 0 and 1 | 20x/11 then (9+2x)/11, continuous flux |
| Convective slab | Unit k, left 1, right outward flux 3u | 1−0.75x |
| Graded diffusion | k=1+x, ends 0 and 1 | log(1+x)/log(2) |

All sources except the plate vanish. The last three use insulated top
and bottom edges. N intervals per direction produce 2N² triangles.
The slab and interface-aligned wall admit exact P1 fields. Order is
omitted at the numerical floor. The smooth nonlinear profiles must
improve by a factor above 3.6 per refinement from N=16 onwards.
The driver also enforces convergence, finite values and case-specific
final error limits. Failures terminate the run.

Reproduce from repository root on Linux with a C++20 compiler.
The checked reference used GCC 14.2.0 on x86_64 and Toxal
de2630cffea3aca83b1096e9d082f3f92775ffe1. Floating-point residuals and
iteration counts may vary with platform. No optional acceleration enabled.

```sh
set -e
v=verification/gen4_fem
out=$(mktemp -d)
g++ -std=c++20 -O2 -ffunction-sections -Iinclude "$v/sweep.cpp" @"$v/sources.txt" -Wl,--gc-sections -o "$out/sweep"
"$out/sweep" > "$out/results.csv"
cat "$out/results.csv"
```
