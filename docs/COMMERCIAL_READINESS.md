# Commercial readiness assessment

Release decision for TOXAL 1.0 Commercial Edition: **NO-GO**. The assessed workflow is a stationary, homogeneous thermal box. The following weights apply only to this Engineering Alpha workflow. Give the full weight only when every named condition is evidenced. Partial work earns zero. Each gate remains mandatory independently of any subtotal.

The [25 November 2026 release-gate inventory](verification/release-gates-2026-11-25.md) records the repository backlog, the adaptive FEM integration, and outstanding platform qualification.

| Gate 1 criterion for the thermal box | Weight | Testable acceptance | Earned |
| --- | ---: | --- | ---: |
| Working model representation | 2 | Stable geometry, mesh, material and study IDs, checked references and physical inputs, selections surviving remeshing | 2 |
| Native persistence | 2 | Version check, deterministic round trip, malformed-input rejection and preserved previous file on failure | 2 |
| Geometry to mesh | 2 | Parametric box, conforming tetrahedra, six selectable sides and successful remesh checks on all axes | 2 |
| Solver execution | 3 | Installed standalone process, exact wall temperature and heat-flow checks, refinement and heat-balance thresholds | 3 |
| Desktop authoring | 2 | Graphical create/edit/save/reopen and run of the supported study | 2 |
| Interactive result inspection | 1 | A user can select a location and inspect a computed field inside the application | 1 |

Earned **12/12** for this workflow. This score describes Engineering Alpha evidence for the thermal box. Full-platform maturity and commercial release remain subject to broader scope and independent gates.

| Area | Evidence on this development line | Open acceptance work |
| --- | --- | --- |
| Solver | Sparse CSR, CG/Jacobi/IC(0), GMRES and BiCGSTAB; true-residual reporting in the thermal runner. Cavity eigenanalysis uses a bounded reference solve. | Sparse eigenanalysis and larger workload qualification |
| Physics | Steady and transient conduction, electrostatics, small-strain isotropic elasticity, Maxwell/cavity, conservative Maxwell-to-thermal coupling and self-consistent stationary thermo-optic feedback have regression suites. Native file workflow covers steady homogeneous isotropic and constant-anisotropic heat. Three orthogonal thermal gradients check all six tensor entries through the saved-project runner. See the [reference flux and power table](THERMAL_PROJECT.md#verification-of-all-six-tensor-entries). | Intended-use boundaries, comparisons with independent solvers and experimental validation |
| Geometry | One parametric box with persistent side selections in a native project | General solid topology, repair and STEP interoperability |
| Meshing | Structured box tetrahedra and tagged Gmsh import in the SDK | Geometry-driven meshing of general solids and broader quality qualification |
| GUI and results | Installed Qt 6 editor for schema-1 isotropic and schema-2 anisotropic projects, separate solver process, cancel, three orthogonal nodal planes, interactive kelvin probe and VTK export | Arbitrary-mesh 3D viewport, project history, usability evaluation |
| Multiphysics | Dedicated DC/Joule/thermal SDK workflows, conservative stationary 3D Maxwell-to-thermal coupling and self-consistent thermo-optic feedback | File-driven coupled model and independent intended-use validation |
| Verification | Analytical tests, conservation, convergence, negative tests and installed consumers. The heated cube has a bounded continuum mean, an independent cell-centred finite-volume comparison, a full-field nodal implementation check, inversion-symmetry checks and a center-peak location check. | External engineering evaluation, experimental evidence and a continuum error bound for local peak temperature |
| Security and reliability | Size-limited project grammar, atomic file publication, CI sanitizer job | Distribution SBOM, dependency review, parser robustness campaign and signed-update verification |
| Licensing | Repository documents pending project-wide terms. Qt for Python is an optional desktop dependency. Core project I/O uses the C++ standard library. | Owner and legal approval for distribution, provenance and dependency audit |
| Distribution | Installable CMake SDK, runner, sample, optional desktop wheel, relocated shared-library runner and installed-consumer tests | Clean-machine installer, upgrade/uninstall tests and release credentials |
| Documentation | Format contract, equations, independent checker, benchmark and SDK installation guide | Product manuals, support and release maintenance procedures |

See the [pinned wall verification report](verification/thermal-project-v1.md), [heated cube comparison](verification/heated-cube.md) and [desktop workflow tests](THERMAL_DESKTOP.md). Gate 2 needs clean installation and external evaluation. Gates 3 and 4 additionally require platform qualification, completed security and licensing reviews, acceptance testing and owner approval for distribution.

Use the [desktop pilot record](THERMAL_DESKTOP.md#independent-first-user-trial)
to collect Gate 2 evidence separately for each intended platform. Keep the
hosted CI run and installed-package smoke test as engineering evidence; neither
replaces an interactive first-user trial or approves shipping the tested
dependencies. Even a successful pilot leaves the commercial release decision
at **NO-GO** until the later gates are evidenced and approved.
