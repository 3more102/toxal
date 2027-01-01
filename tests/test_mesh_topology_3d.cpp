#include "test_framework.hpp"

#include "toxal/fem/mesh3d.hpp"
#include "../src/fem/mesh3d_validation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

[[nodiscard]] double face_normal_dot_outward(
    const toxal::fem::TetrahedralMesh3D& mesh,
    const toxal::fem::BoundaryFace3D& face,
    const toxal::fem::Point3D& center
) {
    const auto& a = mesh.nodes[face[0]];
    const auto& b = mesh.nodes[face[1]];
    const auto& c = mesh.nodes[face[2]];
    const double ux = b.x - a.x;
    const double uy = b.y - a.y;
    const double uz = b.z - a.z;
    const double vx = c.x - a.x;
    const double vy = c.y - a.y;
    const double vz = c.z - a.z;
    const double nx = uy * vz - uz * vy;
    const double ny = uz * vx - ux * vz;
    const double nz = ux * vy - uy * vx;
    const double cx = (a.x + b.x + c.x) / 3.0;
    const double cy = (a.y + b.y + c.y) / 3.0;
    const double cz = (a.z + b.z + c.z) / 3.0;
    return nx * (cx - center.x) +
        ny * (cy - center.y) +
        nz * (cz - center.z);
}

} // namespace

TOXAL_TEST(box_mesh_3d_has_six_tets_per_cell_and_outward_boundary_faces) {
    const auto box = toxal::fem::make_box_mesh_3d(
        0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 1U, 1U, 1U
    );
    TOXAL_REQUIRE(box.mesh.nodes.size() == 8U);
    TOXAL_REQUIRE(box.mesh.elements.size() == 6U);
    TOXAL_REQUIRE(box.boundary_faces.size() == 12U);

    const auto quality = toxal::fem::evaluate_mesh_quality_3d(box.mesh);
    TOXAL_REQUIRE_NEAR(quality.total_volume, 1.0, 1.0e-13);
    TOXAL_REQUIRE(quality.minimum_mean_ratio > 0.0);
    TOXAL_REQUIRE(quality.minimum_dihedral_angle > 0.0);

    const toxal::fem::Point3D center{0.5, 0.5, 0.5};
    for (const auto& face : box.boundary_faces) {
        TOXAL_REQUIRE(face_normal_dot_outward(box.mesh, face, center) > 0.0);
    }
}

TOXAL_TEST(box_mesh_3d_is_conforming_across_multiple_cells) {
    const auto box = toxal::fem::make_box_mesh_3d(
        -1.0, 2.0, 0.0, 2.0, -0.5, 1.5, 2U, 2U, 2U
    );
    TOXAL_REQUIRE(box.mesh.elements.size() == 48U);
    TOXAL_REQUIRE_NEAR(
        toxal::fem::evaluate_mesh_quality_3d(box.mesh).total_volume,
        12.0, 1.0e-12
    );
    TOXAL_REQUIRE(box.boundary_faces.size() == 48U);
}

TOXAL_TEST(tetrahedral_mesh_3d_accepts_both_orientations) {
    auto box = toxal::fem::make_box_mesh_3d(
        0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 1U, 1U, 1U
    );
    std::swap(box.mesh.elements[0][2], box.mesh.elements[0][3]);
    box.mesh.validate();
    TOXAL_REQUIRE_NEAR(
        toxal::fem::evaluate_mesh_quality_3d(box.mesh).total_volume,
        1.0, 1.0e-13
    );
}

TOXAL_TEST(regular_tetrahedron_has_unit_mean_ratio_and_expected_dihedral) {
    const double root3 = std::sqrt(3.0);
    const double root23 = std::sqrt(2.0 / 3.0);
    const toxal::fem::TetrahedralMesh3D mesh{
        {
            {0.0, 0.0, 0.0},
            {1.0, 0.0, 0.0},
            {0.5, root3 / 2.0, 0.0},
            {0.5, root3 / 6.0, root23}
        },
        {{0U, 1U, 2U, 3U}}
    };
    const auto quality = toxal::fem::evaluate_mesh_quality_3d(mesh);
    TOXAL_REQUIRE_NEAR(quality.minimum_mean_ratio, 1.0, 2.0e-13);
    TOXAL_REQUIRE_NEAR(
        quality.minimum_dihedral_angle,
        1.2309594173407747,
        2.0e-12
    );
}

TOXAL_TEST(tetrahedral_mesh_3d_rejects_degenerate_and_nonmanifold_cells) {
    const toxal::fem::TetrahedralMesh3D degenerate{
        {
            {0.0, 0.0, 0.0},
            {1.0, 0.0, 0.0},
            {0.0, 1.0, 0.0},
            {1.0, 1.0, 0.0}
        },
        {{0U, 1U, 2U, 3U}}
    };
    bool rejected_degenerate = false;
    try {
        degenerate.validate();
    } catch (const std::invalid_argument&) {
        rejected_degenerate = true;
    }
    TOXAL_REQUIRE(rejected_degenerate);

    const toxal::fem::TetrahedralMesh3D nonmanifold{
        {
            {0.0, 0.0, 0.0},
            {1.0, 0.0, 0.0},
            {0.0, 1.0, 0.0},
            {0.0, 0.0, 1.0},
            {0.0, 0.0, -1.0},
            {1.0, 1.0, 1.0}
        },
        {
            {0U, 1U, 2U, 3U},
            {0U, 2U, 1U, 4U},
            {0U, 1U, 2U, 5U}
        }
    };
    bool rejected_nonmanifold = false;
    try {
        nonmanifold.validate();
    } catch (const std::invalid_argument&) {
        rejected_nonmanifold = true;
    }
    TOXAL_REQUIRE(rejected_nonmanifold);
}

TOXAL_TEST(tetrahedron_quality_is_invariant_under_uniform_scaling_and_orientation) {
    for (double size : {1.0, 1.0e-90, 1.0e80}) {
        toxal::fem::TetrahedralMesh3D mesh{
            {{0, 0, 0}, {size, 0, 0}, {0, size, 0}, {0, 0, size}},
            {{0, 1, 2, 3}}
        };
        for (int orientation = 0; orientation < 2; ++orientation) {
            const auto quality = toxal::fem::evaluate_mesh_quality_3d(mesh);
            // Three faces are coordinate planes. The fourth has normal (1,1,1).
            TOXAL_REQUIRE_NEAR(quality.minimum_dihedral_angle,
                              std::acos(1.0 / std::sqrt(3.0)), 1.0e-13);
            TOXAL_REQUIRE_NEAR(quality.minimum_mean_ratio,
                              12.0 * std::cbrt(0.25) / 9.0, 1.0e-13);
            std::swap(mesh.elements[0][0], mesh.elements[0][1]);
        }
    }
}

TOXAL_TEST(tetrahedral_mesh_rejects_a_folded_shared_face_and_an_unused_vertex) {
    toxal::fem::TetrahedralMesh3D mesh{
        {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {0.25, 0.25, 0.5}},
        {{0, 1, 2, 3}, {2, 1, 0, 4}}
    };
    for (int invalid_case = 0; invalid_case < 2; ++invalid_case) {
        bool rejected = false;
        try {
            mesh.validate();
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        TOXAL_REQUIRE(rejected);
        mesh.elements.resize(1); // The last vertex now has no supporting cell.
    }
}

TOXAL_TEST(flat_mesh_3d_preserves_ordered_outward_tuples) {
    using namespace toxal::fem;
    auto box=make_box_mesh_3d(0,1,0,1,0,1,1,1,1);
    std::swap(box.mesh.elements.front()[2],box.mesh.elements.front()[3]);
    const std::vector<BoundaryFace3D> previous{
        {0,3,1},{0,1,5},{0,2,3},{0,6,2},{0,5,4},{0,4,6},
        {1,3,7},{5,1,7},{3,2,7},{2,6,7},{4,5,7},{6,4,7}
    };
    TOXAL_REQUIRE(extract_boundary_faces_3d(box.mesh)==previous);
    std::reverse(box.mesh.elements.begin(),box.mesh.elements.end());
    TOXAL_REQUIRE(extract_boundary_faces_3d(box.mesh)==previous);
}

TOXAL_TEST(flat_mesh_3d_distinguishes_duplicate_folded_and_nonmanifold_topology) {
    using namespace toxal::fem;
    const auto reason=[](const TetrahedralMesh3D& mesh) {
        try { mesh.validate(); } catch(const std::invalid_argument& e) {
            return std::string(e.what());
        }
        return std::string{};
    };
    TetrahedralMesh3D mesh{
        {{0,0,0},{1,0,0},{0,1,0},{0,0,1},{0,0,-1},{.25,.25,.5}},
        {{0,1,2,3},{2,0,1,3}}
    };
    TOXAL_REQUIRE(reason(mesh)=="Mesh contains a duplicate tetrahedron.");
    mesh.elements[1]={2,0,1,5};
    TOXAL_REQUIRE(reason(mesh)=="Tetrahedra occupy the same side of a shared face.");
    mesh.elements.insert(mesh.elements.begin()+1,{0,2,1,4});
    TOXAL_REQUIRE(reason(mesh)=="More than two tetrahedra share a face.");
}

TOXAL_TEST(checkpoint_topology_bins_preserve_exact_mesh_validation_and_diagnostic_order) {
    using namespace toxal::fem;
    auto base=make_box_mesh_3d(0,1,0,1,0,1,3,3,3).mesh;
    std::reverse(base.elements.begin(),base.elements.end());
    for (const std::size_t target:{1U,67U,85U,199U,10000U}) {
        detail::validate_checkpoint_mesh_3d(base,target);
        TOXAL_REQUIRE(detail::extract_bounded_boundary_faces_3d(base,target)==
                      detail::extract_bounded_boundary_faces_3d(base,0));
    }
    const auto error=[](const auto& action) {
        try { action(); }
        catch (const std::invalid_argument& e) { return std::string(e.what()); }
        catch (const std::out_of_range& e) { return std::string(e.what()); }
        return std::string{};
    };
    for (const int variant:{0,1,2,3,4,5}) {
        auto mesh=base;
        const auto first=mesh.nodes.size();
        mesh.nodes.insert(mesh.nodes.end(),{{3,3,3},{4,3,3},{3,4,3},{3,3,4},
                                          {3,3,2},{3.5,3.5,4}});
        mesh.elements.push_back({first,first+1,first+2,first+3});
        mesh.elements.push_back({first+2,first+1,first,
                                 variant==0 ? first+5 : first+4});
        if (variant==1) mesh.elements.push_back({first,first+1,first+2,first+5});
        if (variant==2) mesh.elements.push_back(mesh.elements.back());
        if (variant==4) mesh.elements.back()[3]=mesh.nodes.size();
        if (variant==5) mesh.elements.back()[3]=mesh.elements.back()[0];
        const auto expected=error([&]{mesh.validate();});
        TOXAL_REQUIRE(!expected.empty());
        for (const std::size_t target:{1U,67U,85U,199U,10000U}) {
            TOXAL_REQUIRE(error([&]{detail::validate_checkpoint_mesh_3d(mesh,target);})==expected);
            TOXAL_REQUIRE(error([&]{(void)detail::extract_bounded_boundary_faces_3d(mesh,target);})==expected);
        }
    }
}


TOXAL_TEST(checkpoint_binned_duplicates_match_across_distant_element_order) {
    using namespace toxal::fem;
    auto mesh=make_box_mesh_3d(0,1,0,1,0,1,4,3,2).mesh;
    // 144 cells, fewer than 32 cells in any least-vertex group on this box.
    // Place the duplicate at the other end in reversed vertex order; it must
    // still go to the same bucket and retain the duplicate-specific error.
    constexpr std::size_t target=32U;
    std::vector<std::size_t> counts(mesh.nodes.size());
    for (const auto& cell:mesh.elements) ++counts[*std::min_element(cell.begin(),cell.end())];
    auto duplicate=mesh.elements.front();
    const auto first=*std::min_element(duplicate.begin(),duplicate.end());
    ++counts[first];
    TOXAL_REQUIRE(mesh.elements.size()>target);
    TOXAL_REQUIRE(*std::max_element(counts.begin(),counts.end())<=target);
    std::reverse(duplicate.begin(),duplicate.end());
    mesh.elements.push_back(duplicate);
    bool rejected=false;
    try { detail::validate_checkpoint_mesh_3d(mesh,target); }
    catch (const std::invalid_argument& e) {
        rejected=std::string(e.what())=="Mesh contains a duplicate tetrahedron.";
    }
    TOXAL_REQUIRE(rejected);
}

TOXAL_TEST(mesh_quality_summary_preserves_first_worst_cell_and_topology_validation) {
    using namespace toxal::fem;
    TetrahedralMesh3D mesh{
        {
            {0,0,0}, {1,0,0}, {0,1,0}, {0,0,1},
            {2,0,0}, {3,0,0}, {2,1,0}, {2,0,.1},
            {4,0,0}, {5,0,0}, {4,1,0}, {4,0,.1},
        },
        {{0,1,2,3}, {4,5,6,7}, {8,9,10,11}}
    };
    const auto detailed = evaluate_mesh_quality_3d(mesh);
    const auto summary = summarize_mesh_quality_3d(mesh);
    TOXAL_REQUIRE(detailed.elements[1].mean_ratio == detailed.elements[2].mean_ratio);
    TOXAL_REQUIRE(summary.worst_element_index == 1U);
    TOXAL_REQUIRE(summary.total_volume == detailed.total_volume);
    TOXAL_REQUIRE(summary.minimum_mean_ratio == detailed.minimum_mean_ratio);
    TOXAL_REQUIRE(summary.minimum_dihedral_angle == detailed.minimum_dihedral_angle);

    mesh.elements[2] = mesh.elements[1];
    bool rejected = false;
    try {
        (void)summarize_mesh_quality_3d(mesh);
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    TOXAL_REQUIRE(rejected);
}

TOXAL_TEST(tetrahedron_quality_preserves_small_positive_dihedral_angles) {
    // Four vertices of a unit-square projection, one lifted by h. Its
    // minimum internal angle is atan(h / sqrt(1 + h^2)).
    // The old acos(unit-normal dot) rounded to zero at h = 1e-9.
    for (const auto size : {1.0, 1.0e-90, 1.0e80}) {
        for (const auto h : {1.0, 1e-3, 1e-6, 1e-9, 1e-12, 1e-13}) {
            toxal::fem::TetrahedralMesh3D mesh{
                {{0,0,0},{size,0,0},{0,size,0},{size,size,size*h}},
                {{0,1,2,3}}};
            const double reference = std::atan(h / std::hypot(1.0,h));
            do {
                const auto detail = toxal::fem::evaluate_mesh_quality_3d(mesh);
                const auto summary = toxal::fem::summarize_mesh_quality_3d(mesh);
                TOXAL_REQUIRE(detail.minimum_dihedral_angle > 0.0);
                TOXAL_REQUIRE(std::abs(detail.minimum_dihedral_angle/reference-1.0) < 1e-12);
                TOXAL_REQUIRE(detail.minimum_dihedral_angle == summary.minimum_dihedral_angle);
                TOXAL_REQUIRE(detail.minimum_dihedral_angle == detail.elements[0].minimum_dihedral_angle);
                TOXAL_REQUIRE(detail.minimum_mean_ratio == summary.minimum_mean_ratio);
                TOXAL_REQUIRE(detail.total_volume == summary.total_volume);
            } while (std::next_permutation(mesh.elements[0].begin(), mesh.elements[0].end()));
        }
    }
}

TOXAL_TEST(tetrahedron_quality_retains_near_degeneracy_rejection) {
    for (const auto h : {0.0, 1e-16, 1e-15}) {
        const toxal::fem::TetrahedralMesh3D mesh{
            {{0,0,0},{1,0,0},{0,1,0},{1,1,h}},{{0,1,2,3}}};
        bool rejected=false;
        try { static_cast<void>(toxal::fem::summarize_mesh_quality_3d(mesh)); }
        catch (const std::invalid_argument&) { rejected=true; }
        TOXAL_REQUIRE(rejected);
    }
}
