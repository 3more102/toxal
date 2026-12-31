#pragma once
#include "toxal/fem/nedelec_order2_3d.hpp"
#include "toxal/physics/maxwell_cavity_3d.hpp"

namespace toxal::physics {
struct MaxwellCavityOrder2Matrices3D {
    std::vector<fem::NedelecOrder2Dof3D> dofs; // canonical entity/mode order
    std::vector<std::size_t> free_dofs;
    linalg::CsrMatrix stiffness,mass;
};
// First-family degree-2 H(curl) conforming tetrahedra: two edge and two
// triangular-face amplitudes per entity. PEC on the entire exterior;
// positive lossless cellwise isotropic materials. No ports or PML.
[[nodiscard]] MaxwellCavityOrder2Matrices3D assemble_maxwell_cavity_order2_3d(
    const fem::TetrahedralMesh3D&,std::span<const MaxwellCellMaterial3D>);

struct MaxwellCavityOrder2Mode3D {
    double vacuum_wavenumber_squared{},frequency_hz{},relative_residual{};
    std::vector<double> dof_field; // full canonical order, exact zero on PEC
};
struct MaxwellCavityOrder2Result3D {
    std::vector<MaxwellCavityOrder2Mode3D> modes;
    std::size_t nullspace_dimension{},sweeps{};
    double nullspace_cutoff{};
    bool converged{};
};
// Bounded dense reference eigensolver (existing 512-free-DOF limit).
// Filters numerical curl-gradient kernel; not a large-scale solver or
// proof of absence of spurious modes for arbitrary topology.
[[nodiscard]] MaxwellCavityOrder2Result3D solve_maxwell_cavity_order2_3d(
    const MaxwellCavityOrder2Matrices3D&,std::size_t max_modes,
    double relative_nullspace_tolerance=1e-10,
    const linalg::SymmetricEigenOptions& options={});
} // namespace toxal::physics
