#pragma once
#include "toxal/fem/mesh3d.hpp"
#include <optional>
#include <span>
namespace toxal::fem {
struct RT1FluxFaceGeometry3D {
    BoundaryFace3D nodes; // sorted; trace vertex order
    std::size_t first_cell{};
    std::optional<std::size_t> second_cell;
    Point3D first_outward_unit_normal;
    double area_m2{};
};
struct RT1FluxCell3D {
    std::array<Point3D,4> vertices;
    std::array<Point3D,4> flux_at_vertices_W_m2;
    std::array<double,4> affine_source_at_vertices_W_m3;
};
struct RT1FluxOptions3D {
    double absolute_balance_tolerance_W{1e-12};
    double relative_balance_tolerance{1e-10};
    double relative_trace_tolerance{1e-10};
    double absolute_trace_tolerance_W_m2{1e-10};
};
struct RT1FluxResult3D {
    std::vector<RT1FluxFaceGeometry3D> faces;
    std::vector<RT1FluxCell3D> cells;
    double maximum_cell_balance_defect_W{};
    double maximum_divergence_defect_W_m3{};
    double maximum_normal_trace_defect_W_m2{};
    bool audit_pass{};
};
// Stable canonical mesh face order (sorted node ids); each normal points out
// of the lowest-index owning tetrahedron. One P1 normal trace per face.
[[nodiscard]] std::vector<RT1FluxFaceGeometry3D> enumerate_rt1_flux_faces_3d(const TetrahedralMesh3D&);
// Reconstruct actual H(div)-conforming RT1 field from supplied compatible P1
// shared normal traces and affine cell divergence. Reject incompatible mean
// balance before construction; no global PDE solve or inferred trace data.
// Inputs in canonical face and tetrahedron ordering respectively.
[[nodiscard]] RT1FluxResult3D reconstruct_rt1_flux_3d(
    const TetrahedralMesh3D&, std::span<const std::array<double,3>> face_normal_vertex_values_W_m2,
    std::span<const std::array<double,4>> source_vertex_values_W_m3,
    const RT1FluxOptions3D& = {});
// Evaluate the stored RT1 field at simplex barycentric coordinates.
[[nodiscard]] Point3D evaluate_rt1_flux_3d(const RT1FluxCell3D&, const std::array<double,4>& barycentric);
[[nodiscard]] double evaluate_rt1_divergence_3d(const RT1FluxCell3D&, const std::array<double,4>& barycentric);
}
