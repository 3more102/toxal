# Experimental certified planar optical-to-thermal workflow

solve_certified_planar_heat_3d links normal-incidence scalar Helmholtz,
nonmatching planar cell-average transfer, native matrix-free scalar P1 heat
conduction and the exact-real discrete thermal residual enclosure. A full
assembled native FEM retry is optional. The API accepts an already-declared
passive geometry with positive scalar cell conductivity and fixed zero-rise
anchor vertices; every connected component must be anchored. A fixed
reference rise is not an absolute Kelvin reading.

The qualification is staged and fail-closed. First the discrete optical
P1 flux residual, interface jumps and endpoints must satisfy the specified
dimensionless tolerance. Physical incident, reflected, transmitted and
absorbed power use aperture times irradiance in W. The actual deposited
cell densities are integrated using tetrahedral Jacobians and checked
against optical absorption.

The matrix-free native solver is tried first. It is not enough to report
linear convergence: generated heat, signed global weak-form balance and
maximum free weak-equation residual must independently satisfy the W budget.
Only an actual exact-discrete error enclosure at or below the requested
Euclidean nodal temperature-rise tolerance is qualified. An unavailable
enclosure is never silently replaced by an estimated one. If permitted,
an assembled retry is useful for convergence, weak-ledger or enclosure-size
failure; an unavailable enclosure is not retried. Every attempt records
which native method ran, its iteration/operation counts, residual, ledger,
proof status and diagnostic. Failed workflows have an empty qualified field.
Malformed input or geometry throws before publication of qualified results.
Numerical exceptions from a lower-level module can propagate.

The power budget is absolute W plus relative incident W. Neither it nor
the thermal error tolerance certifies a **continuum** model, fabrication,
experimental accuracy, or a physical product. The source is a conservative
cell-average approximation of a constant-aperture normal-incidence optical
profile. No Robin/Neumann data, background heat, nonlinear material,
elastic deformation, optical feedback, lateral optical variation or vector
Maxwell radiation is modeled. The thermal certificate applies only to the
specified P1 discrete system, not the difference between meshes.
