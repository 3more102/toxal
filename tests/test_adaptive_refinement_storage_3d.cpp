#include "test_framework.hpp"
#include "toxal/fem/mesh_refinement_3d.hpp"
#include <vector>
using namespace toxal::fem;
TOXAL_TEST(tetra_adaptive_storage_tracks_sparse_closure) {
    const auto box = make_box_mesh_3d(0,1,0,1,0,1,8,8,8);
    for (const auto& marked : std::vector<std::vector<std::size_t>>{{},{0},{0,1,2,3}}) {
        const auto r=refine_tetrahedra_adaptively_3d(box.mesh,marked,box.boundary_faces);
        TOXAL_REQUIRE(r.mesh.elements.capacity() <= 2*r.mesh.elements.size());
        TOXAL_REQUIRE(r.parent_elements.capacity() <= 2*r.parent_elements.size());
        TOXAL_REQUIRE(r.boundary_faces.capacity() <= 2*r.boundary_faces.size());
        TOXAL_REQUIRE(r.parent_boundary_faces.capacity() <= 2*r.parent_boundary_faces.size());
    }
}
TOXAL_TEST(tetra_adaptive_storage_dense_marking_and_no_boundary) {
    const auto box = make_box_mesh_3d(0,1,0,1,0,1,2,2,2);
    std::vector<std::size_t> all;
    for(std::size_t i=0;i<box.mesh.elements.size();++i)all.push_back(i);
    const auto a=refine_tetrahedra_adaptively_3d(box.mesh,all,box.boundary_faces);
    const auto b=refine_tetrahedra_adaptively_3d(box.mesh,all);
    TOXAL_REQUIRE(a.mesh.elements == b.mesh.elements);
    TOXAL_REQUIRE(a.parent_elements == b.parent_elements);
    TOXAL_REQUIRE(a.midpoint_parent_edges == b.midpoint_parent_edges);
    TOXAL_REQUIRE(a.mesh.elements.size()==8*box.mesh.elements.size());
    TOXAL_REQUIRE(b.boundary_faces.empty());
}
