# Reusable sparse capacity-weighted remap and two adjoints

For strictly positive source volumetric capacity C_i and identical orthogonal domain bounds, let w_di=C_i times the intersection volume of source cell i and destination cell d. Destination capacity mass M_d=sum_i w_di and source mass M_i=C_i V_i are in J/K for thermal inputs. The directed remap P_di=w_di/M_d maps signed intensive values or temperature-like fields from source to destination. Unlike the one-shot capacity-weighted remap it stores sparse geometric overlap masses once for repeated evaluations.

Two reverse operators intentionally differ:
- Euclidean transpose P^T g is the gradient pullback of a scalar functional whose destination gradient is g. It is not generally a reverse conservative temperature remap.
- Capacity-weighted adjoint M_s^-1 P^T M_d v maps destination field v to source under the declared capacity-mass inner products; its entries are w_di/M_i and both forward and weighted adjoint preserve constant fields in exact arithmetic.

The exact finite identities are (P u)^T v = u^T(P^T v) and (P u)^T M_d v = u^T M_s (M_s^-1 P^T M_d v). Native implementation stores overlap masses and independent geometric source masses, uses wide/compensated sums, and reports maximum column mass defect. These are measured floating-point diagnostics, not outward-rounded guarantees or physical validation. Build validates geometry/capacity, limits cells and overlap entries, and leaves no partial operator on failure. Applications validate size/finite values and withhold unrepresentable outputs. No extrapolation, nonlinear capacity, geometry sensitivities, continuum PDE adjoint or actual hardware claim.

The construction sweeps each axis and stores O(K+Ns+Nd) values for K nonzero 3D overlaps. Forward and both reverse applications are O(K+Ns+Nd); the retained sparse overlap storage is a memory/time tradeoff. Repeated applications may amortize construction, but total cost can exceed one-shot remap when reuse count is small. The benchmark reports actual wall time separately from deterministic science outputs; no universal speedup claim.

```bash
bash verification/experiments/weighted_cell_operator_3d/run.sh . /tmp/operator-O2 O2
bash verification/experiments/weighted_cell_operator_3d/run.sh . /tmp/operator-O1 O1
```

Independent exact rational brute-force overlap matrix verifies masses, forward map, both reverse maps and exact duality identities; native rounded field comparisons are scaled by representative field magnitude. Reuse benchmark compares against existing native G6T18 weighted remap on exactly the same positive fields, including maximum field deviation.
