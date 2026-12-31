#pragma once
#include "toxal/fem/p1_flux_3d.hpp"
#include <optional>
namespace toxal::fem {
struct EquilibratedFluxOptions3D {
    linalg::SolverOptions graph_solver{4000,1e-12,0.,linalg::PreconditionerType::Jacobi};
    double absolute_balance_tolerance_W{1e-15};
    double relative_balance_tolerance{1e-12};
};
struct EquilibratedFluxFace3D {
    BoundaryFace3D nodes; // sorted
    std::size_t first_cell{};
    std::optional<std::size_t> second_cell;
    Point3D normal_from_first;
    double area_m2{};
    double raw_first_outward_W{},raw_second_along_first_W{};
    double preliminary_flux_W{},equilibrated_flux_W{};
    bool dirichlet{}; // exterior only; other exterior faces insulated
};
struct EquilibratedFluxCell3D {
    Point3D centroid_m,flux_at_centroid_W_m2;
    // RT0 field q(x)=q(centroid)+slope*(x-centroid), scalar slope W/m^3.
    double slope_W_m3{};
    double source_W{},balance_defect_W{};
    double constitutive_gap_squared_W_K{};
};
struct EquilibratedFluxResult3D {
    std::vector<EquilibratedFluxFace3D> faces;
    std::vector<EquilibratedFluxCell3D> cells;
    linalg::SolverResult graph_solver;
    bool balance_pass{};
    double maximum_preliminary_balance_W{},maximum_final_balance_W{};
    double maximum_raw_interior_jump_W_m2{},maximum_raw_material_jump_W_m2{};
    double constitutive_gap_sqrt_W_K{};
    double maximum_tree_repair_W{};
};
// Conservative face-flux reconstruction for scalar stationary P1 diffusion,
// positive isotropic cell k, constant cell source, declared exterior Dirichlet
// faces and homogeneous Neumann elsewhere. Dirichlet trace is the INPUT
// field's P1 trace; every connected cell component needs a Dirichlet face.
// Graph correction uses positive harmonic face conductances and a spanning
// tree repair. Each interior face has one shared flux, and RT0 normal trace
// is constant on planar faces. Conditional hypercircle energy interpretation
// requires exact admissibility; floating balance_pass is NOT rigorous proof.
// Graph failure is reported independently; no physical/continuum certificate.
[[nodiscard]] EquilibratedFluxResult3D reconstruct_equilibrated_flux_3d(
    const TetrahedralMesh3D&,std::span<const double> conductivity_W_m_K,
    std::span<const double> source_W_m3,std::span<const double> nodal_temperature_K,
    std::span<const BoundaryFace3D> dirichlet_faces,const EquilibratedFluxOptions3D& = {});
}
