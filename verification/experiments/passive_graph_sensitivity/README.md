# G6T05 — reusable steady graph primal/adjoint sensitivity

For a grounded passive finite conductance graph L x = q and a signed linear response J = cᵀx, symmetry permits a single star-mesh elimination factor for both x and λ = L⁻¹c. The factor extends G6T03 by retaining each positive elimination pivot; the source-independent weights already stored in the triangular recipe are reused for the two RHS sweeps.

In exact arithmetic, differentiating Lx=q yields
- ∂J/∂g_ij = −(x_i−x_j)(λ_i−λ_j)
- ∂J/∂s_i = −x_i λ_i
- ∂J/∂q_i = λ_i.

A parallel/reversed edge remains a distinct input coordinate, with the same gradient for an identical unordered pair. Signed functional and source vectors are supported. At zero sink conductance, the derivative is of the smooth finite-matrix extension (positive-side feasible direction), not a promise of validity beyond the grounded passive domain.

The implementation audits original-equation binary64 exported primal and adjoint fields with an observed componentwise relative residual |Lx−q|/(|L||x|+|q|). Work/fill constraints, ungrounded components, unrepresentable values or failed residual screen withhold the gradients. This observed residual is not a forward-error or gradient-error certificate; near-singular or poorly conditioned systems may still be inaccurate. Factor and sweeps use long-double intermediates. No physical validation, optimization convergence or transient equivalence is claimed. Work counts are deterministic operation ledgers, not execution-time or absolute memory.

## Reproduction
Run `bash verification/experiments/passive_graph_sensitivity/run.sh . /tmp/g6t05 O2`
with a C++20 compiler, NumPy and SciPy. The driver makes 144 native calls across four graph families, four sizes (8–64), three signed/compliance/point functionals and three common scales (1e−80,1,1e80). The oracle independently builds dense matrices, solves primal/adjoint systems and checks every gradient; compares central differences of perturbed matrices and checks Euler's common-conductance scale identity. Selected 8-node cases use exact rational Gaussian elimination over binary64 inputs.
