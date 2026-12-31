# Experimental stationary scalar thermoelasticity (3D)

The public header `toxal/physics/thermoelastic_3d.hpp` connects the existing
continuous P1 heat equation to the existing isotropic P1 small-strain elasticity
solver. Inputs share the same mesh coordinates, connectivity and ordering.
Conductivity, elastic moduli, expansion coefficients and stress-free temperatures
can differ per tetrahedron. Temperature has unit kelvin; expansion is per kelvin.

For an element with constant elastic material and expansion coefficient, its
thermal load is exactly integrated by the mean of the four nodal temperature
differences relative to its stress-free temperature. This is consistent with
the constant element displacement gradient:
`epsilon_el = sym(grad(u)) - alpha * mean(T-T_ref) * I`.
Elastic stress and recoverable elastic energy use that projected strain.
For nonuniform temperature inside a cell, returned stress is the element
constant projection, **not** pointwise stress.

Example:

```cpp
#include <toxal/physics/thermoelastic_3d.hpp>
using namespace toxal;
physics::Thermoelastic3DProblem p;
// Supply thermal diffusion mesh, materials and anchored boundary data.
// Supply identical mechanical mesh, material array and rigid-mode restraints.
// Supply one cell_thermal_expansion_per_kelvin and one cell_reference_temperature_kelvin
// per element; leave mechanical.cell_temperature_change_kelvin empty.
auto result = physics::solve_one_way_thermoelastic_3d(p);
```

The call validates mesh alignment and the ownership of the transferred field.
Thermal components must have an absolute reference (Dirichlet or positive Robin);
a compatible pure-Neumann gauge is not a valid temperature for expansion.
An unconverged heat or elasticity stage throws. No coupled result is returned
for a failed stage. Heat balance is the existing weak-form balance, not
pointwise boundary heat flux. Mechanical reaction recovery is opt-in as before.

This is synthetic, stationary, one-way coupling. It does not model feedback of
mechanical deformation on the thermal domain, contact, nonlinear constitutive
response, temperature-dependent elasticity, radiation, plasticity or buckling.
It provides no hardware, fabrication or physical certification.
