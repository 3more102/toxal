#include "test_framework.hpp"
#include "toxal/fem/affine_robin_operator_3d.hpp"
#include "toxal/fem/simplex_quadrature.hpp"
#include "toxal/fem/triangle_p1.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cfenv>
#include <limits>
#include <stdexcept>
#include <vector>
namespace {
using namespace toxal::fem;
const std::array<Point3D,3> unit{{{0,0,0},{1,0,0},{0,1,0}}};
void near(double actual,double expected,double tol=3e-13){
    TOXAL_REQUIRE(std::isfinite(actual));
    if(expected==0)TOXAL_REQUIRE(actual==0);
    else TOXAL_REQUIRE(std::abs(actual/expected-1)<=tol);
}
template<class F>void rejects(F f){
    bool yes=false;try{f();}catch(const std::invalid_argument&){yes=true;}TOXAL_REQUIRE(yes);
}
}
TOXAL_TEST(affine_robin_exact_cubic_moments_and_degree_two_counterexample){
    const std::array<double,3> h{1,0,0},ambient{1,0,0},u{};
    const auto r=integrate_affine_robin_face_3d(unit,h,ambient,u);
    near(r.area,.5);near(r.matrix[0][0],.05);
    near(r.matrix[0][1],1./60);near(r.matrix[1][1],1./60);near(r.matrix[1][2],1./120);
    for(unsigned i=0;i<3;++i){
        near(r.ambient_load[i],r.matrix[i][0]);
        near(r.outward_nodal_heat[i],-r.matrix[i][0]);
    }
    near(r.net_outward_heat,-1./12);near(r.weighted_temperature_gap,std::sqrt(.05));
    double old=0,high=0;
    for(auto q:triangle_face_degree_two_quadrature)old+=q.weight*std::pow(q.shape[0],3);
    for(auto q:triangle_degree_four_quadrature)high+=q.weight*std::pow(triangle_p1_shape_values(q.r,q.s)[0],3);
    near(old,11./216);
    TOXAL_REQUIRE(std::abs(old-r.matrix[0][0])>9e-4);
    near(high,r.matrix[0][0]);
}
TOXAL_TEST(affine_robin_constant_matrix_load_and_heat){
    const auto r=integrate_affine_robin_face_3d(unit,{3,3,3},{1,1,1},{2,2,2});
    for(unsigned i=0;i<3;++i){
        for(unsigned j=0;j<3;++j)near(r.matrix[i][j],i==j?.25:.125);
        near(r.ambient_load[i],.5);near(r.outward_nodal_heat[i],.5);
    }
    near(r.net_outward_heat,1.5);near(r.weighted_temperature_gap,std::sqrt(1.5));
}
TOXAL_TEST(affine_robin_permutation_invariance_and_positive_matrix){
    const std::array<Point3D,3> vertices{{{1,2,-1},{2,3,1},{-1,4,2}}};
    const std::array<double,3> h{0,2,5},a{-3,2,4},u{1,-2,3};
    const auto base=integrate_affine_robin_face_3d(vertices,h,a,u);
    std::array<unsigned,3> p{0,1,2};
    do{
        std::array<Point3D,3> v{};std::array<double,3> hh{},aa{},uu{};
        for(unsigned i=0;i<3;++i){v[i]=vertices[p[i]];hh[i]=h[p[i]];aa[i]=a[p[i]];uu[i]=u[p[i]];}
        const auto r=integrate_affine_robin_face_3d(v,hh,aa,uu);
        near(r.net_outward_heat,base.net_outward_heat);near(r.weighted_temperature_gap,base.weighted_temperature_gap);
        for(unsigned i=0;i<3;++i){
            near(r.ambient_load[i],base.ambient_load[p[i]]);near(r.outward_nodal_heat[i],base.outward_nodal_heat[p[i]]);
            for(unsigned j=0;j<3;++j){near(r.matrix[i][j],base.matrix[p[i]][p[j]]);TOXAL_REQUIRE(r.matrix[i][j]==r.matrix[j][i]);}
        }
    }while(std::next_permutation(p.begin(),p.end()));
    // Strict SPD for a nonzero nonnegative affine transfer; positive principal minors.
    auto m=base.matrix;
    TOXAL_REQUIRE(m[0][0]>0&&m[0][0]*m[1][1]-m[0][1]*m[1][0]>0);
    const double det=m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])
        -m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])
        +m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]);
    TOXAL_REQUIRE(det>0);
}
TOXAL_TEST(affine_robin_large_common_temperature_and_extreme_positive_transfer){
    const std::array<double,3> huge{1e308,1e308,1e308};
    auto same=integrate_affine_robin_face_3d(unit,{1e-200,1e-200,1e-200},huge,huge);
    near(same.net_outward_heat,0);near(same.weighted_temperature_gap,0);
    for(unsigned i=0;i<3;++i){near(same.outward_nodal_heat[i],0);near(same.ambient_load[i],1e108/6);}
    auto r=integrate_affine_robin_face_3d(unit,{1e200,1e200,1e200},{0,0,0},{1e-100,1e-100,1e-100});
    near(r.net_outward_heat,5e99);near(r.weighted_temperature_gap,std::sqrt(.5));
    auto zero=integrate_affine_robin_face_3d(unit,{0,0,0},{1,2,3},{4,5,6});
    near(zero.net_outward_heat,0);near(zero.weighted_temperature_gap,0);
    for(auto row:zero.matrix)for(auto x:row)near(x,0);
}
TOXAL_TEST(affine_robin_boundary_assembly_cube_analytic_integrals){
    for(std::size_t n:{1,2,4}){
        auto box=make_box_mesh_3d(0,1,0,1,0,1,n,n,n);
        std::vector<double> u;for(auto p:box.mesh.nodes)u.push_back(1+p.x);
        std::vector<AffineRobinFaceData3D> faces;
        for(auto f:box.boundary_faces){
            std::reverse(f.begin(),f.end());
            std::array<double,3> h{};for(unsigned i=0;i<3;++i)h[i]=1+box.mesh.nodes[f[i]].x;
            faces.push_back({f,h,{0,0,0}});
        }
        auto r=assemble_affine_robin_boundary_3d(box.mesh,u,faces);
        near(r.net_outward_heat,43./3);near(r.weighted_temperature_gap,std::sqrt(24.));
        double sum=0;for(auto q:r.outward_nodal_heat){TOXAL_REQUIRE(q>=0);sum+=q;}
        near(sum,r.net_outward_heat);TOXAL_REQUIRE(r.faces.size()==faces.size());
    }
}
TOXAL_TEST(affine_robin_rejects_invalid_geometry_coefficients_and_faces){
    rejects([&]{(void)integrate_affine_robin_face_3d(unit,{1,-1,1},{0,0,0},{0,0,0});});
    rejects([&]{(void)integrate_affine_robin_face_3d(unit,{1,1,1},{0,NAN,0},{0,0,0});});
    auto degenerate=unit;degenerate[2]=degenerate[1];
    rejects([&]{(void)integrate_affine_robin_face_3d(degenerate,{1,1,1},{0,0,0},{0,0,0});});
    const TetrahedralMesh3D m{{{0,0,0},{1,0,0},{0,1,0},{0,0,1},{0,0,-1}},{{0,1,2,3},{0,2,1,4}}};
    const std::array<double,5> u{};
    const std::array<AffineRobinFaceData3D,1> internal{{{{0,1,2},{1,1,1},{0,0,0}}}};
    rejects([&]{(void)assemble_affine_robin_boundary_3d(m,u,internal);});
    const std::array<AffineRobinFaceData3D,2> duplicate{{{{0,1,3},{1,1,1},{0,0,0}},{{3,1,0},{1,1,1},{0,0,0}}}};
    rejects([&]{(void)assemble_affine_robin_boundary_3d(m,u,duplicate);});
    rejects([&]{(void)assemble_affine_robin_boundary_3d(m,std::span(u).first(3),{});});
    bool overflow=false;
    try{(void)integrate_affine_robin_face_3d(unit,{1e308,1e308,1e308},{1e308,1e308,1e308},{0,0,0});}
    catch(const std::overflow_error&){overflow=true;}
    TOXAL_REQUIRE(overflow);
}
TOXAL_TEST(affine_robin_exact_products_recover_ill_conditioned_signed_load){
    // Actual pre-refinement oracle failure retained as a focused regression.
    const std::array<Point3D,3> p{{{-327680,98304,-163840},
        {-294912,106496,-167936},{-344064,163840,-131072}}};
    const auto r=integrate_affine_robin_face_3d(p,{2e100,7e100,1.1e101},
        {2e120,-7e120,1.1e121},{-1.1e121,8e120,-1.1e121});
    near(r.ambient_load[1],5.6693431435847567e212);
    // The first long-double matrix-vector implementation returned
    // 5.7072474531799853e212, 0.6686% relative error from cancellation.
}
TOXAL_TEST(affine_robin_rejects_non_nearest_rounding){
    const int old=std::fegetround();
    TOXAL_REQUIRE(std::fesetround(FE_DOWNWARD)==0);
    bool rejected=false;
    try{(void)integrate_affine_robin_face_3d(unit,{1,1,1},{0,0,0},{1,1,1});}
    catch(const std::invalid_argument&){rejected=true;}
    catch(...){std::fesetround(old);throw;}
    TOXAL_REQUIRE(std::fesetround(old)==0);
    TOXAL_REQUIRE(rejected);
}
