# Opt-in cubic integration for transient P1 thermal storage

Select `TransientHeatCapacityQuadrature3D::DegreeThree` in
`TransientHeat3DProblem::capacity_quadrature` with a time-dependent volumetric
capacity callback. The existing four-point degree-two integration remains
the default. The positive eight-point tetrahedron rule integrates
`C(x,t) phi_i phi_j` exactly for spatially affine C at each sampled time
on an affine tetrahedron, up to roundoff. The endpoint time rule is
unchanged; arbitrary nonlinear spatial capacity is not integrated exactly.
Conductivity uses its original quadrature even when both materials vary.
The higher-order path evaluates the capacity twice as often per tetrahedron
and per material build, so enable it for accuracy, not speed.

## Independent solution

On the unit cube, with interior nodes perturbed deterministically while
the boundary stays fixed:

```text
T(x,t) = 2 + x + t
C(x,y,t) = 1 + x + t(1+y)/4
Q(x,y,t) = d(CT)/dt = 1 + x + (1+y)(2+x+2t)/4
K(t) = 1/8 or 1/8 + t/16
outward flux = +K(t) at x=0, -K(t) at x=1, zero elsewhere
integral C T dV = 23/6 + 39t/16 + 3t^2/8
```

The exact temperature is a P1 field and the source/flux are affine in time,
so the Crank–Nicolson endpoint average is exact. The volumetric source uses
its separate degree-three rule. The witness independently checks the nodal
temperatures and integrated source, storage and balance at four fixed or
unequal accepted adaptive steps. An invalid capacity at a new endpoint, an
unsupported static capacity selection and an unknown enum are rejected;
none may publish an accepted step.

```sh
cmake --build build --target toxal_dynamic_capacity_quadrature
ctest --test-dir build -R '^toxal_dynamic_capacity_quadrature$' --output-on-failure
./build/toxal_dynamic_capacity_quadrature medium
./build/toxal_dynamic_capacity_quadrature large
```

## Measurements

Linux Xeon Platinum 8370C, GCC 14.2 Release, CPU affinity 0–7,
1 GiB virtual address cap. Two repeats at each of 3,072, 24,576 and
196,608 tetrahedra (729, 4,913 and 35,937 free DOFs). All compared
numerical measurements and field fingerprints matched across repeats.
To check the unchanged default, the same fixed-step witness was compiled
against the pre-change library with the new enum assignment and unsupported
controls removed, and only the two degree-two fixed runs selected. All
four-frame fingerprints and diagnostics matched the post-change default,
for both static and evolving conductivity at all three grid sizes.

On the largest mesh, the fixed-step error with static conductivity
was 9.64e-9 K at degree two and 3.42e-12 K at degree three; with
dynamic conductivity it was 8.75e-9 K and 2.14e-12 K. The degree-three
adaptive run had 5.64e-12 K maximum error; all energy balance residuals
were below 1.78e-15 J on this mesh. This is an accuracy control, not a
speedup; the optional rule is not enabled implicitly. All five runs
together took 14.17–14.48 s and peaked below 144 MiB RSS. Timing
includes the per-frame verification. Raw data are in
[the evidence directory](../../docs/verification/thermal-dynamic-capacity-quadrature/).

The Linux Release build passed 662 unit tests and 129 CTest groups.
The option is currently a C++ API selection only; no project-file,
Windows, vendor or endurance result is implied.
