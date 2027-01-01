#include "test_framework.hpp"
#include "toxal/fem/affine_tensor_residual_3d.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>
namespace {
using namespace toxal::fem;
TetrahedralMesh3D tet(){return {{{0,0,0},{1,0,0},{0,1,0},{0,0,1}},{{0,1,2,3}}};}
AffineTensorResidualCell3D constant(SymmetricTensor3D k,double f=0){
    AffineTensorResidualCell3D r{};r.conductivity.fill(k);r.source.fill(f);return r;
}
void near(double got,double expected,double tol=3e-13){
    TOXAL_REQUIRE(std::isfinite(got));
    if(expected==0)TOXAL_REQUIRE(got==0);
    else TOXAL_REQUIRE(std::abs(got/expected-1)<=tol);
}
template<class F> void rejects(F f){bool yes=false;try{f();}catch(const std::invalid_argument&){yes=true;}TOXAL_REQUIRE(yes);}
}
TOXAL_TEST(affine_tensor_exact_volume_and_natural_face_masses){
    auto m=tet();const std::array<double,4> u{0,1,0,0};
    auto c=constant({1,1,1,0,0,0});
    for(unsigned a=0;a<4;++a)c.conductivity[a].xx=1+m.nodes[a].x;
    c.source={0,1,2,3};
    const std::array<AffineNeumannResidualFace3D,1> n{{{{2,0,1},{3,1,2}}}};
    const std::array<AffineRobinResidualFace3D,1> r{{{{3,0,2},2,{3,1,2}}}};
    const auto x=estimate_affine_tensor_residual_3d(m,u,std::span(&c,1),n,r);
    near(x.cells[0].flux_divergence,-1);
    near(x.cells[0].strong_residual_l2,std::sqrt(13./12));
    near(x.cells[0].volume_indicator,std::sqrt(13./6));
    TOXAL_REQUIRE(x.faces.size()==2);
    for(const auto& f:x.faces){
        if(f.kind==AffineResidualFaceKind3D::Neumann)near(f.mismatch_l2,std::sqrt(25./12));
        else near(f.mismatch_l2,std::sqrt(77./6));
    }
    near(x.global_indicator,std::sqrt(13./6+std::sqrt(2.)*(25./12+77./6)));
}
TOXAL_TEST(affine_tensor_manufactured_anisotropic_linear_field_zero_residual){
    for(std::size_t n:{1,2,4}){
        auto m=make_box_mesh_3d(0,1,0,1,0,1,n,n,n).mesh;
        for(std::size_t c=0;c<m.elements.size();c+=2)std::swap(m.elements[c][1],m.elements[c][2]);
        std::vector<double>u;for(auto p:m.nodes)u.push_back(p.x);
        std::vector<AffineTensorResidualCell3D> data;
        for(auto t:m.elements){
            auto c=constant({2,3,4,0,0,0},-1.25);
            for(unsigned a=0;a<4;++a){
                auto p=m.nodes[t[a]];c.conductivity[a].xx=2+p.x;c.conductivity[a].xy=.25*p.y;
            }
            data.push_back(c);
        }
        std::vector<AffineNeumannResidualFace3D> neumann;std::vector<AffineRobinResidualFace3D> robin;
        for(const auto& f:extract_boundary_faces_3d(m)){
            auto all=[&](unsigned axis,double x){
                for(auto j:f){const auto p=m.nodes[j];const std::array<double,3> v{p.x,p.y,p.z};if(v[axis]!=x)return false;}return true;};
            if(all(0,1))robin.push_back({f,2,{2.5,2.5,2.5}});
            else{
                double q=all(0,0)?2.:all(1,1)?-.25:0.;
                neumann.push_back({f,{q,q,q}});
            }
        }
        auto x=estimate_affine_tensor_residual_3d(m,u,data,neumann,robin);
        TOXAL_REQUIRE(x.global_indicator<2e-14);
        for(const auto& c:x.cells)near(c.flux_divergence,-1.25);
        // Source-only estimate would not vanish for f=-1.25.
    }
}
TOXAL_TEST(affine_tensor_interior_linear_jump_counted_once_and_split){
    TetrahedralMesh3D m{{{0,0,0},{1,0,0},{0,1,0},{0,0,1},{0,0,-1}},{{0,1,2,3},{0,2,1,4}}};
    const std::array<double,5> u{0,0,0,1,-1};
    std::array<AffineTensorResidualCell3D,2> c{constant({1,1,1,0,0,0}),constant({3,3,3,0,0,0})};
    c[0].conductivity[1].zz=2;
    auto x=estimate_affine_tensor_residual_3d(m,u,c);
    TOXAL_REQUIRE(x.faces.size()==1);
    near(x.faces[0].mismatch_l2,std::sqrt(17./12));
    near(x.global_indicator,std::sqrt(std::sqrt(2.)*17./12));
    for(const auto& a:x.cells){
        near(a.flux_divergence,0);
        near(a.volume_indicator,0);
        near(a.interior_indicator,x.global_indicator/std::sqrt(2.));
    }
}
TOXAL_TEST(affine_tensor_vertex_permutation_and_face_reordering){
    auto m=tet();const std::array<double,4>u{2,-1,3,4};
    auto orig=constant({2,3,4,.25,-.5,.5});
    for(unsigned i=0;i<4;++i){orig.conductivity[i].xx+=i;orig.source[i]=i-1.;}
    const std::array<AffineNeumannResidualFace3D,1> n{{{{0,1,2},{1,-2,3}}}};
    auto ref=estimate_affine_tensor_residual_3d(m,u,std::span(&orig,1),n);
    do{
        auto c=orig;for(unsigned i=0;i<4;++i){
            auto j=m.elements[0][i];c.conductivity[i]=orig.conductivity[j];c.source[i]=orig.source[j];
        }
        const std::array<AffineNeumannResidualFace3D,1> reordered{{{{2,0,1},{3,1,-2}}}};
        auto x=estimate_affine_tensor_residual_3d(m,u,std::span(&c,1),reordered);
        near(x.global_indicator,ref.global_indicator);
        near(x.cells[0].flux_divergence,ref.cells[0].flux_divergence);
    }while(std::next_permutation(m.elements[0].begin(),m.elements[0].end()));
}
TOXAL_TEST(affine_tensor_constant_extreme_flux_zero_divergence_and_tiny_source){
    auto m=tet();const std::array<double,4>u{0,1e-100,0,0};
    auto c=constant({1e300,1e300,1e300,0,0,0},1e-200);
    const auto a=estimate_affine_tensor_residual_3d(m,u,std::span(&c,1));
    near(a.cells[0].flux_divergence,0);
    near(a.cells[0].strong_residual_l2,1e-200/std::sqrt(6.));
    near(a.global_indicator,1e-200/std::sqrt(3.));
    const std::array<double,4> offset{1e308,1e308,1e308,1e308};
    c.source.fill(0);
    near(estimate_affine_tensor_residual_3d(m,offset,std::span(&c,1)).global_indicator,0);
}
TOXAL_TEST(affine_tensor_rejects_invalid_source_tensor_shape_and_boundary){
    auto m=tet();const std::array<double,4>u{};
    auto c=constant({1,1,1,0,0,0});
    rejects([&]{(void)estimate_affine_tensor_residual_3d(m,std::span(u).first(3),std::span(&c,1));});
    rejects([&]{(void)estimate_affine_tensor_residual_3d(m,u,{});});
    c.source[0]=NAN;
    rejects([&]{(void)estimate_affine_tensor_residual_3d(m,u,std::span(&c,1));});
    c=constant({1,1,1,0,0,0});c.conductivity[3].xy=1.1;
    rejects([&]{(void)estimate_affine_tensor_residual_3d(m,u,std::span(&c,1));});
    c=constant({1,1,1,0,0,0});
    const std::array<AffineNeumannResidualFace3D,2> n{{{{0,1,2},{0,0,0}},{{2,1,0},{0,0,0}}}};
    rejects([&]{(void)estimate_affine_tensor_residual_3d(m,u,std::span(&c,1),n);});
    const std::array<AffineRobinResidualFace3D,1> r{{{{0,1,2},-1,{0,0,0}}}};
    rejects([&]{(void)estimate_affine_tensor_residual_3d(m,u,std::span(&c,1),{},r);});
    const std::array<AffineNeumannResidualFace3D,1> bad{{{{0,1,9},{0,0,0}}}};
    rejects([&]{(void)estimate_affine_tensor_residual_3d(m,u,std::span(&c,1),bad);});
}
