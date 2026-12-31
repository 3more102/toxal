# Temperature-dependent thermal material tables

The C++ SDK reads a small SI table via
`toxal::model::read_tabulated_thermal_material_3d(std::istream&)`
from `toxal/model/tabulated_thermal_material_3d.hpp`. It returns an
owning `NonlinearHeatMaterial3D` for the existing production Picard
step or its adaptive step-doubling trial. It does not change the
temperature-independent project-file schema or add a GUI workflow.

Example (synthetic verification values, not engineering material data):

```text
TOXAL_THERMAL_MATERIAL_V1 K J/(m3*K) W/(m*K)
300 100 2 3 4 0 0 0
310 200 4 5 6 1 0 0
330 240 6 7 8 0 1 0
400 380 8 9 10 0 0 0
```

Each record is `T C Kxx Kyy Kzz Kxy Kxz Kyz`. Temperature is absolute,
positive and strictly increasing. C is positive volumetric differential
capacity; the tensor K is symmetric, in global axes, and each tabulated
value is validated by the existing conductivity validator. The exact
header declares SI units and format version. Whitespace delimiters,
blank lines, CRLF, and an optional final newline are supported. The
reader rejects unknown units, missing/extra fields, nonfinite values,
degenerate tensors, fewer than two records, more than 4,096 records,
and overlong lines. It does not silently clamp or extrapolate outside
the closed temperature interval.

Within each interval, C and all K components use linear interpolation.
In exact arithmetic, the convex combination of SPD tensors remains SPD.
The capacity callback computes the piecewise integral of C divided by
the temperature difference by combining segment means. It never
subtracts absolute enthalpies and uses C(T) at equal temperatures.
The solver evaluates the material at Picard trial temperatures; an
out-of-range trial is rejected instead of silently extending the data.

For a uniform insulated box, the example table gives H(320)−H(300) =
3,600 J/m³ across the 310 K knot. One second under a constant 3,600
W/m³ heat source yields 320 K. The C++ regression exercises that through
the production nonlinear solve on a 48-tetrahedron mesh. Rotation of
material axes, property databases, and commercial comparison are not
included here.

For a small end-to-end run, build with `TOXAL_BUILD_EXAMPLES=ON` and
invoke:

```bash
./build/toxal_tabulated_thermal_material_3d examples/tabulated_thermal_material_3d/synthetic.table 300 3600 1
```

The last three inputs are the initial temperature in kelvins, uniform
power density in W/m³, and step duration in seconds. The example uses a
fixed, insulated one-metre cube (48 tetrahedra) and prints the first
nodal temperature; it is not a general-purpose project interface.

## Local material temperature sensitivity

`read_tabulated_thermal_material_3d_with_sensitivity(input, grouped)`
returns the existing nonlinear material law and a callable `sensitivity(T)`
sharing one immutable validated table. The point result exposes heat
capacity C(T)=dH/dT, the six conductivity components K(T), and the local
analytic slopes dC/dT and dK/dT. It uses the same piecewise-linear model,
without a finite difference or new material database.

At an interior knot the below/above fields are separate one-sided slopes;
between knots they are equal. At the two endpoints only the inward
direction is defined. Nonfinite or out-of-domain T is rejected, and a
nonrepresentable slope throws overflow_error rather than silently
returning infinity; the original material callbacks remain usable.
Signed cross-term differences that overflow before division are scaled
by 1/2 in numerator and denominator. Conductivity is W/(m K), its
temperature derivative W/(m K²), capacity J/(m³ K), its derivative
J/(m³ K²). Derivative tensors need not be positive definite.

Example (synthetic data, not actual material calibration):
```cpp
std::istringstream input("TOXAL_THERMAL_MATERIAL_V1 K J/(m3*K) W/(m*K)\n"
                         "300 100 2 3 4 0 0 0\n"
                         "310 200 4 5 6 1 0 0\n"
                         "330 240 6 7 8 0 1 0\n");
const auto law = toxal::model::read_tabulated_thermal_material_3d_with_sensitivity(input);
const auto point = law.sensitivity(310.);
 // point.below->capacity_per_kelvin = 10
 // point.above->capacity_per_kelvin = 2
```

This is constitutive temperature sensitivity, not the derivative of a
complete PDE solve with respect to geometry or fit coefficients, or a
material's experimentally measured derivative. No physical signoff.
