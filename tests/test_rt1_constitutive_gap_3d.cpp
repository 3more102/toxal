#include "test_framework.hpp"
#include "toxal/fem/rt1_constitutive_gap_3d.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>
namespace {
using namespace toxal::fem;
TetrahedralMesh3D tet(){return {{{0,0,0},{1,0,0},{0,1,0},{0,0,1}},{{0,1,2,3}}};}
RT1FluxCell3D cell(const TetrahedralMesh3D& m) {
    RT1FluxCell3D c{};
    for(unsigned i=0;i<4;++i)c.vertices[i]=m.nodes[m.elements[0][i]];
    return c;
}
void near(double got,double want,double tolerance=3e-13){
    TOXAL_REQUIRE(std::isfinite(got));
    if(want==0)TOXAL_REQUIRE(got==0);
    else TOXAL_REQUIRE(std::abs(got/want-1)<=tolerance);
}
const std::array<double,4> zero{};
const std::array<SymmetricTensor3D,1> identity{{{1,1,1,0,0,0}}};
template<class F>void rejects(F f){
    bool yes=false;try{f();}catch(const std::invalid_argument&){yes=true;}
    TOXAL_REQUIRE(yes);
}
}
TOXAL_TEST(rt1_gap_exact_quadratic_unit_tetra){
    auto m=tet();auto c=cell(m);
    c.affine_source_at_vertices_W_m3={0,4,0,0};
    // q=(x^2-x,xy,xz); exact monomial moment integral = 2/315.
    const auto r=compute_rt1_constitutive_gap_3d(m,zero,identity,std::span(&c,1));
    near(r.global_gap,std::sqrt(2./315));
    near(r.maximum_cell_gap,r.global_gap);near(r.cell_gaps.at(0),r.global_gap);
}
TOXAL_TEST(rt1_gap_constitutive_zero_and_anisotropic_constant_inverse){
    auto m=tet();auto c=cell(m);
    std::array<double,4> u{0,1,-2,3};
    const std::array<SymmetricTensor3D,1> k{{{2,3,4,.25,-.5,.75}}};
    c.flux_at_vertices_W_m2.fill({0,3.5,-10});
    const auto r=compute_rt1_constitutive_gap_3d(m,u,k,std::span(&c,1));
    near(r.global_gap,0);
    const std::array<SymmetricTensor3D,1> diag{{{2,3,5,0,0,0}}};
    c.flux_at_vertices_W_m2.fill({2,3,5});
    near(compute_rt1_constitutive_gap_3d(m,zero,diag,std::span(&c,1)).global_gap,std::sqrt(10./6));
}
TOXAL_TEST(rt1_gap_vertex_order_invariance_full_spd){
    auto m=tet();auto c=cell(m);
    c.flux_at_vertices_W_m2={Point3D{1,2,3},Point3D{-4,5,6},Point3D{7,8,-9},Point3D{2,-3,1}};
    c.affine_source_at_vertices_W_m3={1,2,-4,8};
    const auto orig=c;
    std::array<double,4> u{3,-4,5,2};
    const std::array<SymmetricTensor3D,1> k{{{2,3,5,.25,-.5,.5}}};
    const auto ref=compute_rt1_constitutive_gap_3d(m,u,k,std::span(&c,1)).global_gap;
    do {
        for(unsigned i=0;i<4;++i){
            const auto j=m.elements[0][i];
            c.vertices[i]=orig.vertices[j];c.flux_at_vertices_W_m2[i]=orig.flux_at_vertices_W_m2[j];
            c.affine_source_at_vertices_W_m3[i]=orig.affine_source_at_vertices_W_m3[j];
        }
        near(compute_rt1_constitutive_gap_3d(m,u,k,std::span(&c,1)).global_gap,ref);
    }while(std::next_permutation(m.elements[0].begin(),m.elements[0].end()));
}
TOXAL_TEST(rt1_gap_actual_reconstruction_on_refined_box){
    // q=(x²,xy,xz), div(q)=4x. Trace supplied on actual shared faces.
    for(std::size_t n:{1,2,4}) {
        auto m=make_box_mesh_3d(0,1,0,1,0,1,n,n,n).mesh;
        for(std::size_t i=0;i<m.elements.size();i+=2)std::swap(m.elements[i][1],m.elements[i][2]);
        const auto fs=enumerate_rt1_flux_faces_3d(m);
        std::vector<std::array<double,3>> trace;
        for(const auto& f:fs){
            std::array<double,3> a{};
            for(unsigned j=0;j<3;++j){
                const auto p=m.nodes[f.nodes[j]];
                const auto normal=f.first_outward_unit_normal;
                a[j]=p.x*(p.x*normal.x+p.y*normal.y+p.z*normal.z);
            }
            trace.push_back(a);
        }
        std::vector<std::array<double,4>> src;
        for(const auto& c:m.elements){
            std::array<double,4>a{};for(unsigned j=0;j<4;++j)a[j]=4*m.nodes[c[j]].x;
            src.push_back(a);
        }
        auto reconstructed=reconstruct_rt1_flux_3d(m,trace,src);
        TOXAL_REQUIRE(reconstructed.audit_pass);
        std::vector<double> u;
        for(const auto& p:m.nodes)u.push_back(p.x);
        const std::vector<SymmetricTensor3D> k(m.elements.size(),{2,3,5,0,0,0});
        const auto r=compute_rt1_constitutive_gap_3d(m,u,k,reconstructed.cells);
        near(r.global_gap,std::sqrt(.1+2./3+2+1./27+1./45),5e-13);
        double sum=0;
        for(double g:r.cell_gaps)sum=std::hypot(sum,g);
        near(sum,r.global_gap);
    }
}
TOXAL_TEST(rt1_gap_extreme_tensor_and_source_offset){
    auto m=tet();auto c=cell(m);
    c.flux_at_vertices_W_m2.fill({1e150,1e-150,1});
    c.affine_source_at_vertices_W_m3.fill(1e308);
    const std::array<SymmetricTensor3D,1> k{{{1e300,1e-300,1,0,0,0}}};
    const std::array<double,4> u{1e308,1e308,1e308,1e308};
    near(compute_rt1_constitutive_gap_3d(m,u,k,std::span(&c,1)).global_gap,std::sqrt(.5));
    for(double x:{1e-300,1e300}){
        c.flux_at_vertices_W_m2.fill({x,0,0});
        const std::array<SymmetricTensor3D,1> a{{{x,x,x,0,0,0}}};
        near(compute_rt1_constitutive_gap_3d(m,zero,a,std::span(&c,1)).global_gap,std::sqrt(x)/std::sqrt(6.));
    }
}
TOXAL_TEST(rt1_gap_geometry_scaling_constant_flux){
    for(double s:{.125,8.,1024.}){
        auto m=tet();for(auto& p:m.nodes){p.x*=s;p.y*=s;p.z*=s;}
        auto c=cell(m);c.flux_at_vertices_W_m2.fill({1,2,3});
        near(compute_rt1_constitutive_gap_3d(m,zero,identity,std::span(&c,1)).global_gap,
            std::sqrt(14./6)*std::pow(s,1.5));
    }
}
TOXAL_TEST(rt1_gap_rejects_mismatch_nonfinite_and_invalid_spd){
    auto m=tet();auto c=cell(m);
    rejects([&]{(void)compute_rt1_constitutive_gap_3d(m,std::span(zero).first(3),identity,std::span(&c,1));});
    rejects([&]{(void)compute_rt1_constitutive_gap_3d(m,zero,{},std::span(&c,1));});
    rejects([&]{(void)compute_rt1_constitutive_gap_3d(m,zero,identity,{});});
    std::swap(c.vertices[0],c.vertices[1]);
    rejects([&]{(void)compute_rt1_constitutive_gap_3d(m,zero,identity,std::span(&c,1));});
    c=cell(m);c.flux_at_vertices_W_m2[1].x=INFINITY;
    rejects([&]{(void)compute_rt1_constitutive_gap_3d(m,zero,identity,std::span(&c,1));});
    c=cell(m);c.affine_source_at_vertices_W_m3[0]=NAN;
    rejects([&]{(void)compute_rt1_constitutive_gap_3d(m,zero,identity,std::span(&c,1));});
    c=cell(m);const std::array<SymmetricTensor3D,1> k{{{1,1,1,1.1,0,0}}};
    rejects([&]{(void)compute_rt1_constitutive_gap_3d(m,zero,k,std::span(&c,1));});
}
TOXAL_TEST(rt1_gap_rejects_unrepresentable_final_norm){
    auto m=tet();auto c=cell(m);c.flux_at_vertices_W_m2.fill({1e308,0,0});
    const std::array<SymmetricTensor3D,1> k{{{1e-308,1e-308,1e-308,0,0,0}}};
    bool yes=false;try{(void)compute_rt1_constitutive_gap_3d(m,zero,k,std::span(&c,1));}
    catch(const std::overflow_error&){yes=true;}
    TOXAL_REQUIRE(yes);
}
