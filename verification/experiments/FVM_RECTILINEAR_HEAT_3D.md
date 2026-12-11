# Rectilinear grids for 3D finite-volume heat

The optional `SteadyHeat3DProblem::axis_faces_m` holds x, y and z face
coordinates (metres). An empty axis retains uniform spacing. A supplied
axis starts at zero, ends at its declared length and has exactly one more
face than cells. Positions must strictly increase and have representable
cell centers. This extension changes the C++ struct layout; rebuild clients.

The operator uses the actual face areas and both adjacent half-cell thermal
resistances. Walls sample fields at actual face centers and, for convection,
add the film resistance. The transient cell mass and volume-source integrals
use each cell's volume. Geometry storage is O(nx + ny + nz), not another
dense cell field. Uniform geometry uses the original constant-volume path.
The feature handles scalar and grid-aligned diagonal conductivity, with
existing steady, fixed and adaptive solvers. It is neither a nonorthogonal
mesh nor local octree refinement. Strong mesh grading can worsen conditioning;
reported accuracy gains are specific to the tested boundary layer.

## Reproduction

```sh
c++ -std=c++20 -O3 -DNDEBUG -Iinclude \
    verification/experiments/verify_fvm_rectilinear_heat_3d.cpp \
    build/libtoxal_core.a -o verify-rectilinear
for n in 8 16 32 64 96; do
    ./verify-rectilinear "$n" uniform
    ./verify-rectilinear "$n" graded
done
```

The steady manufactured temperature is `300 + exp(-18 x)` K; both
x-face temperatures are exact and all other boundaries are insulated.
The source uses an independent analytic cell integral. The graded
fixture changes only the x faces to `(i/n)^2`. Columns are grid type, n,
cell count, solver API seconds, CG iterations, maximum temperature
error (K), generated heat (W), outward heat (W), worst local defect (W).

At the same 262,144 cells, max temperature error fell from 0.00938863 K
to 0.00130231 K (86.1% lower) for this case. The graded errors on 16/32/64
grids show orders of about 2.00 and 2.00. The graded 884,736-cell case
solved in 3.064 s with 220,524 KiB peak RSS on Linux, GCC 14.2, Xeon 8573C,
pinned to one core. Its max temperature error was 0.000578987 K, with
global balance error 4.83e-10 W against the independent integral and local
defect 1.21e-10 W. This is one measured solve, not an endurance or speedup
claim. A separate alternating comparison retained the exact scalar
temperature and energy-ledger fingerprint.

The test suite also checks a two-layer slab with sharply different normal
conductivities and Robin cooling, malformed coordinate grids, and an
independent volume/source/flux transient case with varying cell capacity.
