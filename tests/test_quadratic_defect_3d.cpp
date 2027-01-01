#include "test_framework.hpp"
#include "toxal/fem/quadratic_defect_3d.hpp"
#include <algorithm>
#include <limits>

using namespace toxal::fem;
namespace {
TetrahedralMesh3D tetra() { return {{{0,0,0},{1,0,0},{0,1,0},{0,0,1}},{{0,1,2,3}}}; }
template<class F> bool rejected(F f) { try {f();} catch(const std::invalid_argument&) {return true;} return false; }
}
TOXAL_TEST(quadratic_defect_single_bubble_exact) {
    const auto m=tetra();
    const std::vector<double> d(4,0), e{1,0,0,0,0,0};
    const auto n=compute_quadratic_defect_norms_3d(m,d,e);
    TOXAL_REQUIRE_NEAR(n.l2,std::sqrt(4.0/315),1e-15);
    TOXAL_REQUIRE_NEAR(n.h1_seminorm,std::sqrt(0.8),1e-15);
    TOXAL_REQUIRE_NEAR(n.h1,std::sqrt(0.8+4.0/315),1e-15);
}
TOXAL_TEST(quadratic_defect_constant_huge_offset) {
    auto m=tetra();
    const std::vector<double> d(4,1e308), e(6,0);
    const auto n=compute_quadratic_defect_norms_3d(m,d,e);
    TOXAL_REQUIRE_NEAR(n.l2/1e308,1/std::sqrt(6.0),2e-15);
    TOXAL_REQUIRE(n.h1_seminorm==0);
}
TOXAL_TEST(quadratic_defect_orientation_and_edge_numbering) {
    auto m=tetra();
    const auto edges=quadratic_defect_edges_3d(m);
    const std::vector<double> d{1,2,3,-2},e{3,-1,2,4,0,-3};
    const auto a=compute_quadratic_defect_norms_3d(m,d,e);
    m.elements[0]={3,1,0,2};
    TOXAL_REQUIRE(quadratic_defect_edges_3d(m)==edges);
    const auto b=compute_quadratic_defect_norms_3d(m,d,e);
    TOXAL_REQUIRE_NEAR(a.l2,b.l2,2e-15);
    TOXAL_REQUIRE_NEAR(a.h1_seminorm,b.h1_seminorm,1e-14);
}
TOXAL_TEST(quadratic_defect_manufactured_interpolation_orders) {
    for (std::size_t n : {1,2,4,8}) {
        const auto m=make_box_mesh_3d(0,1,0,1,0,1,n,n,n).mesh;
        const auto edges=quadratic_defect_edges_3d(m);
        std::vector<double> d(m.nodes.size(),0),e;
        for (const auto p:edges) {const auto dx=m.nodes[p[0]].x-m.nodes[p[1]].x; e.push_back(-dx*dx/4);}
        const auto a=compute_quadratic_defect_norms_3d(m,d,e);
        const double h=1/static_cast<double>(n);
        TOXAL_REQUIRE_NEAR(a.l2,h*h/std::sqrt(30.0),2e-15);
        TOXAL_REQUIRE_NEAR(a.h1_seminorm,h/std::sqrt(3.0),2e-15);
    }
}
TOXAL_TEST(quadratic_defect_validation) {
    const auto m=tetra();
    std::vector<double> d(4,0), e(6,0);
    TOXAL_REQUIRE(rejected([&]{(void)compute_quadratic_defect_norms_3d(m,std::span(d).first(3),e);}));
    TOXAL_REQUIRE(rejected([&]{(void)compute_quadratic_defect_norms_3d(m,d,std::span(e).first(5));}));
    d[0]=std::numeric_limits<double>::infinity();
    TOXAL_REQUIRE(rejected([&]{(void)compute_quadratic_defect_norms_3d(m,d,e);}));
    d[0]=0; e[0]=std::numeric_limits<double>::quiet_NaN();
    TOXAL_REQUIRE(rejected([&]{(void)compute_quadratic_defect_norms_3d(m,d,e);}));
}
TOXAL_TEST(quadratic_defect_independent_existing_duffy_cross_check) {
    const auto m=make_box_mesh_3d(0,1,0,1,0,1,3,3,3).mesh;
    const auto edges=quadratic_defect_edges_3d(m);
    std::vector<double> d(m.nodes.size(),0),e,interpolation;
    for (const auto p:edges) {
        const auto& a=m.nodes[p[0]];const auto& b=m.nodes[p[1]];
        const auto dx=a.x-b.x,dy=a.y-b.y,dz=a.z-b.z;
        e.push_back(-(dx*dx+2*dy*dy+3*dz*dz+dx*dy)/4);
    }
    const auto f=[](double x,double y,double z){return x*x+2*y*y+3*z*z+x*y;};
    for(const auto& p:m.nodes)interpolation.push_back(f(p.x,p.y,p.z));
    const auto a=compute_quadratic_defect_norms_3d(m,d,e);
    const auto b=compute_error_norms_3d(m,interpolation,{f,
      [](double x,double y,double){return 2*x+y;},
      [](double x,double y,double){return 4*y+x;},
      [](double,double,double z){return 6*z;}});
    TOXAL_REQUIRE_NEAR(a.l2,b.l2,2e-15);
    TOXAL_REQUIRE_NEAR(a.h1_seminorm,b.h1_seminorm,2e-14);
}
