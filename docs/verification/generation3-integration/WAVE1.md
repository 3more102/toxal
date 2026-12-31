# Generation 3 integrated research wave 1

Separate public research review; untouched public main. Parent is the
verified generation-two combined CI foundation commit
`74316200d1d87ab238a78ea240ab3e86edae2eaa` with tree
`f9dcb0ee0ddc2b32094d5252cf1c15c76fe53c18`.

This tree integrates eight generation-three independently qualified native
research tracks: T01 degree-2 H(curl) cavity FEM, T02 unsplit CPML, T04 passive
Lorentz dispersive FDTD, T05 adaptive Bloch gap screening (with its exact
spectral derivative prerequisite), T06 scalar optical cavity, T11 safeguarded
ILU(0), T12 algebraic multigrid, T13 matrix-free diffusion. All patches applied
without source conflicts; CMake registration reconciled to retain previous
native targets and add the new ones. Original operators and legacy algorithms
remain unless explicitly described in the corresponding verified patch.

Actual incremental Release build executed all 239 actions. Full configured
native regression **144/144 CTest targets passed** (124.10 s observed under
shared CPU); the aggregate native target ran 783 tests and zero failures.
Standalone numerical evidence for each lane (analytical/independent sparse,
field/energy/residual and convergence) remains separately documented. Native
unit suite included the previous G2 thermoelastic cross test and new core
solver registrations. The earlier installed consumer/CI evidence belongs to
the G2 baseline; this branch's hosted research workflow must run independently.

Scope is a numerical research preview of ideal declared models, not general
full-wave extraction, physical/device measurements, unconditional stability,
GPU acceleration or production certification. Matrix-free memory reductions
and preconditioner iteration gains are observed only on specified fixtures;
wall-time and memory tradeoffs are retained. Incomplete or ill-conditioned
solutions are reported as such.
