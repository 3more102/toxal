# One-dimensional optical Helmholtz FEM

The C++20 API in toxal/physics/optical_helmholtz_1d.hpp solves normal-incidence scattering on a piecewise-constant passive, isotropic, nonmagnetic material mesh. It returns complex nodal E fields, complex reflection and transmission amplitudes, power fractions, individual element absorptance and a signed global energy residual.

With s=k0*x and exp(-i omega t), the dimensionless equation is -E''-epsilon_r E=0. The consistent P1 element matrix has diagonal 1/h-epsilon_r*h/3 and off-diagonal -1/h-epsilon_r*h/6. Outgoing impedance conditions are d_n E-i*n*E=0 at the exit and d_n E-i*n*E=-2i*n at the entrance for unit incoming E. The endpoint terms subtract i*n from the diagonal. A complex tridiagonal adjacent-pivoted direct solver uses O(N) storage and arithmetic. Reference planes are the mesh endpoints; exterior indices must be positive and real.

R=|E_left-1|^2, T=(n_exit/n_incident)|E_right|^2, A=sum Im(epsilon_r)*integral |E_h|^2 ds/n_incident. Element integrals are exact for the P1 field. The reported residual 1-R-T-A is computed independently of the absorption integral, not used to define A. A small residual verifies discrete power balance but does not imply spatial accuracy; refine the mesh and compare fields and powers. The solver does not guarantee accuracy on under-resolved or ill-conditioned meshes.

CTest target toxal_optical_helmholtz_1d_tests compares complex amplitudes and absorptance against the existing analytical layer cascade for transparent, absorbing and metal-like slabs, checks uniform wave convergence, power conservation, pivoting and invalid input. Run with the existing default build and ctest presets.

Scope: driven 1D scalar FEM, not a general 2D/3D vector Maxwell solver, eigenmode solver, PML, or self-consistent nonlinear solver.

## Graded multilayer verification

The regression suite additionally exercises three dielectric/metal-like layers with unequal thicknesses, unequal real exterior indices (1.3 and 1.8), and a nonuniform mesh with local node coordinate proportional to (j/m)^1.25. An independent exact solution propagates the state [E,dE/ds] backward across each homogeneous layer using complex sine and cosine; the exit outgoing wave is normalized to unit incoming electric amplitude at the entrance. This moderate-thickness test reference is not a replacement for a stable scattering cascade in thick, highly attenuating stacks.

Checks cover complex scattering amplitudes, second-order transmission convergence between 80 and 160 elements per layer, electric fields at material interfaces, individual layer absorption against the exact difference of normalized Poynting flux, global discrete energy balance, translation of the reference planes with the mesh, and reciprocal power transmission under reversal. The reversed mesh is regraded rather than geometrically mirrored, so its reciprocity tolerance includes discretization error. All checks run in the existing Helmholtz CTest target.

## Finite scalar matched-layer reference

The separate `solve_matched_layer_1d` function is a homogeneous,
normal-incidence P1 verification model. It leaves the original two-port
solver unchanged. With the exp(-i omega t) convention and a right-going wave,
the physical coordinate is stretched by a derivative
`S = 1 + i sigma_max ((x-x_pml)/L)^p` in the right-hand layer, and
`S = 1` before it. The weak form uses the cell-average stretch in
the reciprocal-stretch stiffness and stretched mass. The left boundary
injects a unit incident wave; the right boundary is a zero-field wall.

In the continuum reference the wall reflects with unit amplitude locally.
At the left launch plane, its returning amplitude is
`r = -exp(2 i k0 n ((x_end-x_left) + i sigma_max L/(p+1)))`.
This captures finite-layer truncation; a finite wall-backed layer is
not claimed to achieve zero reflection. The test checks complex amplitude
against that independent reference under mesh refinement, checks full
reflection at zero grading, and rejects amplifying grading. It does not
report power absorption as a material property, nor establish vector,
oblique, dispersive, or evanescent-wave PML accuracy. A general 3D PML and
wave ports remain separate work.

Reference: Steven G. Johnson,
[Notes on Perfectly Matched Layers](https://arxiv.org/abs/2108.05348),
complex coordinate stretching and one-dimensional scalar waves.

### Oblique TE incidence through passive slabs

The additive `solve_te_oblique_matched_layer_1d` reference accepts one passive
permittivity per physical cell and a homogeneous lossless exit medium
continued into the layer. The conserved normalized tangential wavenumber
is beta = n_incident sin(theta); in the weak form the unstretched TE
mass uses epsilon_r - beta^2, and the layer uses the exit's
(n_exit^2 - beta^2) times the stretch. The incident boundary uses
n_incident cos(theta). Critical and evanescent exits are rejected by
this propagating-only reference. A two-slab test compares complex
reflection with an independent backward transfer calculation across both
slabs and the continuously stretched wall-backed layer, on two mesh sizes.
This is TE only and does not make the corresponding TM or full-vector claim.

### Oblique TM incidence and a conducting wall

The separate `solve_tm_oblique_matched_layer_1d` model uses the scalar
`Z0 H_y`, normalized to unit incident magnetic scalar. With s = k0 x
and PML derivative S, its stiffness coefficient is 1/(epsilon_r S)
and its mass coefficient is S (epsilon_r - beta^2)/epsilon_r.
The model keeps the wall node: zero tangential electric field on
the conducting wall is the natural zero weighted magnetic derivative,
not a zero magnetic field. It reports tangential electric reflection
with the opposite sign to the reflected magnetic amplitude.

A two-slab independent transfer calculation uses the magnetic field
and its weighted derivative to verify the complex reflection and
mesh refinement. A homogeneous normal-incidence test compares the
TE and TM electric reflections. As with TE, the homogeneous exit
must propagate; critical and evanescent exits are intentionally
outside scope. TM also excludes zero physical permittivity. This is
a scalar reference, not general vector or wave-port qualification.

### Interior slab at cutoff versus a cutoff exit

A physical slab can have epsilon_r - beta^2 = 0 (zero normal
wavenumber) while the separate exit medium still propagates. This is not
the rejected critical-exit case. The exact backward transfer for the
state [u, a du/ds] tends to [u - L (a du/ds)/a, a du/ds] over a
normalized slab length L, with a = 1 for TE and a = 1/epsilon_r for TM.
The regression uses the continuous sine-over-argument limit to verify
complex reflection at, just below, and just above the slab cutoff without
dividing by the normal wavenumber. It also checks that the field varies
linearly inside the exactly critical slab and that the reflection error
falls under refinement. Critical or evanescent exits remain outside
the matched-layer solver's supported scope.
