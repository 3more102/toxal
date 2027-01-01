#include "test_framework.hpp"
#include "toxal/fem/mesh_refinement_3d.hpp"
#include <array>
#include <limits>
using namespace toxal::fem;
TOXAL_TEST(exact_dorfler_hidden_positive_tail_theta_one){
    const auto tiny=std::numeric_limits<double>::denorm_min();
    const std::array<double,4> v{tiny,0,1,std::ldexp(1.,-200)};
    TOXAL_REQUIRE(mark_dorfler_elements_3d(v,1.)==std::vector<std::size_t>({2,3,0}));
}
TOXAL_TEST(exact_dorfler_hidden_positive_tail_half){
    const auto tiny=std::numeric_limits<double>::denorm_min();
    const std::array<double,3> v{1,1,tiny};
    TOXAL_REQUIRE(mark_dorfler_elements_3d(v,.5)==std::vector<std::size_t>({0,1}));
    TOXAL_REQUIRE(mark_dorfler_elements_3d(v,std::nextafter(.5,0.))==std::vector<std::size_t>({0}));
}
TOXAL_TEST(exact_dorfler_exact_threshold_and_adjacent_binary64){
    const std::array<double,4> v{1,1,1,1};
    TOXAL_REQUIRE(mark_dorfler_elements_3d(v,.5)==std::vector<std::size_t>({0,1}));
    TOXAL_REQUIRE(mark_dorfler_elements_3d(v,std::nextafter(.5,1.))==std::vector<std::size_t>({0,1,2}));
    TOXAL_REQUIRE(mark_dorfler_elements_3d(v,std::nextafter(.5,0.))==std::vector<std::size_t>({0,1}));
}
TOXAL_TEST(exact_dorfler_square_extremes){
    const double max=std::numeric_limits<double>::max(),tiny=std::numeric_limits<double>::denorm_min();
    const std::array<double,4> v{max,tiny,max,0};
    TOXAL_REQUIRE(mark_dorfler_elements_3d(v,.5)==std::vector<std::size_t>({0,2}));
    TOXAL_REQUIRE(mark_dorfler_elements_3d(v,tiny)==std::vector<std::size_t>({0}));
    const std::array<double,3> s{tiny,2*tiny,tiny};
    TOXAL_REQUIRE(mark_dorfler_elements_3d(s,.5)==std::vector<std::size_t>({1}));
    TOXAL_REQUIRE(mark_dorfler_elements_3d(s,.75)==std::vector<std::size_t>({1,0}));
}
TOXAL_TEST(exact_dorfler_refinement_uses_true_bulk_prefix){
    const auto box=make_box_mesh_3d(0,1,0,1,0,1,1,1,1);
    const std::array<double,6> v{1,1,std::ldexp(1.,-100),0,0,0};
    const auto actual=refine_tetrahedra_by_indicators_3d(box.mesh,v,.5,box.boundary_faces);
    TOXAL_REQUIRE(actual.marked_elements==std::vector<std::size_t>({0,1}));
    const auto expected=refine_tetrahedra_adaptively_3d(box.mesh,std::array<std::size_t,2>{0,1},box.boundary_faces);
    TOXAL_REQUIRE(actual.refinement.mesh.elements==expected.mesh.elements);
    TOXAL_REQUIRE(actual.refinement.midpoint_parent_edges==expected.midpoint_parent_edges);
    TOXAL_REQUIRE(actual.refinement.parent_elements==expected.parent_elements);
    TOXAL_REQUIRE(actual.refinement.boundary_faces==expected.boundary_faces);
}
