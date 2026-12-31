# Experimental prescribed-eigenstrain adjoint sensitivity

`solve_elastic_thermal_sensitivity_3d` in
`toxal/physics/linear_elasticity_3d.hpp` evaluates a linear weighted nodal
displacement objective and its derivatives with respect to independent
per-tetrahedron temperature changes and thermal expansion coefficients.
Supply finite Cartesian weights for every node and both cellwise thermal
arrays. The usual elastic material, mesh and nonthermal loads are fixed.

With fixed prescribed DOFs, the free equations are

```text
K_ff u_f = f_f + sum_e L_e alpha_e dT_e - K_fc u_c
J = w_f^T u_f + w_c^T u_c
K_ff lambda_f = w_f
lambda_c = 0
dJ/ddT_e = alpha_e (3 lambda_Lame + 2 mu) V_e div(lambda)_e
dJ/dalpha_e = dT_e (3 lambda_Lame + 2 mu) V_e div(lambda)_e
```

The native P1 solver assembles the same symmetric eliminated matrix once.
It solves primal and adjoint using that matrix and, when explicitly selected,
uses the existing cached IC(0) factor. The original solver path is unchanged.
Fixed-value weights contribute to the objective but not its sensitivity.
Negative expansion and cooling are valid. Both solves must converge or the
sensitivity call throws; no partial derivative record is returned. Derivatives
are returned in input cell order and carry the objective's units divided by
the respective parameter's units.

This is a local mathematical derivative of a prescribed eigenstrain solution
with a fixed elastic operator. It does not differentiate heat conduction,
geometric shape, elasticity moduli, constraints, nonlinear constitutive laws,
or a general coupled multiphysics model. It is not a physical design or
certification result.
