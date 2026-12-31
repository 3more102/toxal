#include "test_framework.hpp"
#include "toxal/physics/maxwell_cavity_order2_3d.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <numbers>

using namespace toxal;
using namespace toxal::fem;
using namespace toxal::physics;
namespace {
template<class F> bool rejects(F f) {
    try{f();}catch(const std::invalid_argument&){return true;}return false;
}
}
TOXAL_TEST(nedelec_order2_gradient_kernel_and_lowest_order_embedding) {
    TetrahedralMesh3D mesh{{{0,0,0},{1.1,.1,.2},{.1,1.3,.1},{.2,.1,1.5}},{{0,1,2,3}}};
    const auto high=make_nedelec_order2_tetrahedron_3d(mesh,0);
    const auto low=make_nedelec_tetrahedron_3d(mesh,0);
    // Each low-order edge field is recovered by summing lambda_k W_ij
    // over k, with a face relation lambda_a W_bc+lambda_b W_ca+lambda_c W_ab=0.
    const auto q=evaluate_nedelec_order2_3d(high,.17,.23,.29);
    const auto q0=evaluate_nedelec_basis_3d(low,.17,.23,.29);
    for(unsigned e=0;e<6;++e) {
        const auto [i,j]=tetrahedron_local_edges[e];
        EdgeVector3D v{},c{};
        auto add=[&](unsigned k,double sign) {
            for(unsigned d=0;d<3;++d){v[d]+=sign*q.value[k][d];c[d]+=sign*q.curl[k][d];}
        };
        add(2*e,1.);add(2*e+1,1.);
        for(unsigned k=0;k<4;++k)if(k!=i&&k!=j) {
            std::array<unsigned,3> face{k,static_cast<unsigned>(i),static_cast<unsigned>(j)};
            std::sort(face.begin(),face.end());
            unsigned f=12;
            while(f<20&&high.dofs[f].nodes!=std::array<std::size_t,3>{face[0],face[1],face[2]})f+=2;
            TOXAL_REQUIRE(f<20);
            if(k==face[0])add(f,1.);
            else if(k==face[1])add(f+1,-1.);
            else {add(f,-1.);add(f+1,-1.);}
        }
        for(unsigned d=0;d<3;++d) {
            TOXAL_REQUIRE_NEAR(v[d],q0[e][d],1e-14);
            TOXAL_REQUIRE_NEAR(c[d],low.curls[e][d],1e-14);
        }
    }
    // grad(lambda_i^2) = 2*lambda_i*sum_j W_ji; only edge amplitudes.
    for(unsigned n=0;n<4;++n) {
        for(double r:{.1,.2,.3}) {
            const auto qg=evaluate_nedelec_order2_3d(high,r,.2,.1);
            std::array<double,4> lambda{.7-r,r,.2,.1};
            EdgeVector3D field{},curl{};
            for(unsigned k=0;k<12;++k) {
                const auto [a,b,c]=high.basis_indices[k];
                if(a!=n)continue;
                const double s=b==n?-2.:2.;
                for(unsigned d=0;d<3;++d){field[d]+=s*qg.value[k][d];curl[d]+=s*qg.curl[k][d];}
            }
            for(unsigned d=0;d<3;++d) {
                TOXAL_REQUIRE_NEAR(field[d],2*lambda[n]*high.gradients[n][d],1e-14);
                TOXAL_REQUIRE_NEAR(curl[d],0.,1e-14);
            }
        }
    }
    TOXAL_REQUIRE(rejects([&]{(void)evaluate_nedelec_order2_3d(high,NAN,0,0);}));
}
TOXAL_TEST(nedelec_order2_shared_face_tangential_trace_all_permutations) {
    TetrahedralMesh3D mesh{{{0,0,0},{1,0,0},{0,1,0},{.1,.2,1},{.3,.1,-1}},
                           {{0,1,2,3},{4,2,0,1}}};
    const std::array<double,5> bary{.2,.3,.5,0.,0.};
    auto c=mesh.elements[0];std::sort(c.begin(),c.end());
    unsigned checks=0;
    do {
        mesh.elements[0]=c;
        const auto a=make_nedelec_order2_tetrahedron_3d(mesh,0);
        const auto va=evaluate_nedelec_order2_3d(a,bary[c[1]],bary[c[2]],bary[c[3]]);
        auto d=mesh.elements[1];std::sort(d.begin(),d.end());
        do {
            mesh.elements[1]=d;
            const auto b=make_nedelec_order2_tetrahedron_3d(mesh,1);
            const auto vb=evaluate_nedelec_order2_3d(b,bary[d[1]],bary[d[2]],bary[d[3]]);
            std::map<NedelecOrder2Dof3D,EdgeVector3D> traces;
            for(unsigned j=0;j<20;++j)traces[b.dofs[j]]=vb.value[j];
            for(unsigned i=0;i<20;++i) {
                const auto found=traces.find(a.dofs[i]);
                const EdgeVector3D zero{};
                const auto& f=found==traces.end()?zero:found->second;
                TOXAL_REQUIRE_NEAR(va.value[i][0],f[0],2e-15);
                TOXAL_REQUIRE_NEAR(va.value[i][1],f[1],2e-15);
                ++checks;
            }
        }while(std::next_permutation(d.begin(),d.end()));
    }while(std::next_permutation(c.begin(),c.end()));
    TOXAL_REQUIRE(checks==24u*24u*20u);
}
TOXAL_TEST(maxwell_order2_cavity_pec_spectrum_nullity_and_refinement) {
    double previous=1.;
    for(unsigned n:{1u,2u}) {
        const auto mesh=make_box_mesh_3d(0,1,0,1,0,1,n,n,n).mesh;
        std::vector<MaxwellCellMaterial3D> material(mesh.elements.size());
        const auto a=assemble_maxwell_cavity_order2_3d(mesh,material);
        const auto r=solve_maxwell_cavity_order2_3d(a,3);
        TOXAL_REQUIRE(r.converged&&r.modes.size()==3);
        TOXAL_REQUIRE(r.nullspace_dimension==(n==1?1u:27u));
        const double ref=2*std::numbers::pi*std::numbers::pi;
        const double err=std::abs(std::sqrt(r.modes[0].vacuum_wavenumber_squared/ref)-1.);
        TOXAL_REQUIRE(err<previous);previous=err;
        for(const auto& m:r.modes) {
            TOXAL_REQUIRE(m.relative_residual<2e-10);
            for(std::size_t i=0;i<a.dofs.size();++i)
                if(!std::binary_search(a.free_dofs.begin(),a.free_dofs.end(),i))
                    TOXAL_REQUIRE_NEAR(m.dof_field[i],0.,0.);
        }
        TOXAL_REQUIRE(a.free_dofs.size()==(n==1?14u:196u));
        for(auto& m:material)m.relative_permittivity=4.;
        const auto d=solve_maxwell_cavity_order2_3d(assemble_maxwell_cavity_order2_3d(mesh,material),1);
        TOXAL_REQUIRE(d.converged);
        TOXAL_REQUIRE_NEAR(d.modes[0].frequency_hz/r.modes[0].frequency_hz,.5,1e-10);
        material[0].relative_permittivity={4.,.1};
        TOXAL_REQUIRE(rejects([&]{(void)assemble_maxwell_cavity_order2_3d(mesh,material);}));
    }
    TOXAL_REQUIRE(previous<.004);
}
TOXAL_TEST(maxwell_order2_bounds_and_honest_dense_limit) {
    const auto mesh=make_box_mesh_3d(0,1,0,1,0,1,3,3,3).mesh;
    std::vector<MaxwellCellMaterial3D> material(mesh.elements.size());
    auto a=assemble_maxwell_cavity_order2_3d(mesh,material);
    TOXAL_REQUIRE(a.free_dofs.size()==774);
    TOXAL_REQUIRE(rejects([&]{(void)solve_maxwell_cavity_order2_3d(a,1);}));
    TOXAL_REQUIRE(rejects([&]{(void)assemble_maxwell_cavity_order2_3d(mesh,std::span<const MaxwellCellMaterial3D>{});}));
    auto e=make_nedelec_order2_tetrahedron_3d(mesh,0);
    e.volume=0.;
    TOXAL_REQUIRE(rejects([&]{(void)nedelec_order2_element_matrices_3d(e);}));
    e=make_nedelec_order2_tetrahedron_3d(mesh,0);
    e.basis_indices[0][0]=4;
    TOXAL_REQUIRE(rejects([&]{(void)evaluate_nedelec_order2_3d(e,0,0,0);}));
    fem::TetrahedralMesh3D single;
    single.nodes={{0,0,0},{1,0,0},{0,1,0},{0,0,1}};single.elements={{0,1,2,3}};
    TOXAL_REQUIRE(rejects([&]{(void)assemble_maxwell_cavity_order2_3d(single,std::span<const MaxwellCellMaterial3D>(material.data(),1));}));
}
