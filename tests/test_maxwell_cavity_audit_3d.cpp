#include "test_framework.hpp"
#include "toxal/physics/maxwell_cavity_sparse_3d.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
using namespace toxal;
using namespace toxal::physics;
namespace {
auto box(){return fem::make_box_mesh_3d(0,1,0,.8,0,.6,2,2,2).mesh;}
std::vector<double> gradient(const fem::TetrahedralMesh3D& mesh,const MaxwellCavityMatrices3D& mat){
 std::vector<bool> in(mesh.nodes.size(),true);for(auto f:fem::extract_boundary_faces_3d(mesh))for(auto i:f)in[i]=false;
 std::vector<double> g(mat.edges.size());
 for(std::size_t i=0;i<g.size();++i)g[i]=double(in[mat.edges[i][1]])-double(in[mat.edges[i][0]]);
 return g;
}
}
TOXAL_TEST(maxwell_cavity_audit_native_mode_and_amplitude_invariance){
 auto m=box();auto mat=assemble_maxwell_cavity_3d(m,std::vector<MaxwellCellMaterial3D>(m.elements.size()));
 auto r=solve_maxwell_cavity_3d(mat,2);TOXAL_REQUIRE(r.converged);
 auto a=audit_maxwell_cavity_modes_3d(m,mat,r.modes);
 TOXAL_REQUIRE(a.passed&&a.gradient_dimension==1&&a.relative_curl_gradient_defect<1e-13);
 for(auto& mode:r.modes){for(auto& x:mode.edge_field)x*=1e-80;mode.relative_residual=1.;}
 auto b=audit_maxwell_cavity_modes_3d(m,mat,r.modes);
 TOXAL_REQUIRE(b.passed);
 for(std::size_t i=0;i<a.modes.size();++i){
   TOXAL_REQUIRE_NEAR(a.modes[i].gradient_mass_fraction,b.modes[i].gradient_mass_fraction,1e-12);
   TOXAL_REQUIRE_NEAR(a.modes[i].rayleigh_wavenumber_squared,b.modes[i].rayleigh_wavenumber_squared,1e-10);
 }
}
TOXAL_TEST(maxwell_cavity_audit_catches_gradient_and_pec_and_eigenvalue_mutants){
 auto m=box();auto mat=assemble_maxwell_cavity_3d(m,std::vector<MaxwellCellMaterial3D>(m.elements.size()));
 auto r=solve_maxwell_cavity_3d(mat,1);auto mode=r.modes.front();
 auto g=gradient(m,mat);for(std::size_t i=0;i<g.size();++i)mode.edge_field[i]+=g[i];
 mode.relative_residual=0.;
 auto a=audit_maxwell_cavity_modes_3d(m,mat,std::span(&mode,1));
 TOXAL_REQUIRE(!a.passed&&a.modes[0].gradient_mass_fraction>.1);
 mode=r.modes.front();
 for(std::size_t i=0;i<mat.edges.size();++i)if(!std::binary_search(mat.free_edges.begin(),mat.free_edges.end(),i)){mode.edge_field[i]=1e-30;break;}
 a=audit_maxwell_cavity_modes_3d(m,mat,std::span(&mode,1));
 TOXAL_REQUIRE(!a.passed&&!a.modes[0].exact_pec);
 mode=r.modes.front();mode.vacuum_wavenumber_squared*=1.1;mode.relative_residual=0.;
 a=audit_maxwell_cavity_modes_3d(m,mat,std::span(&mode,1));
 TOXAL_REQUIRE(!a.passed&&a.modes[0].relative_rayleigh_mismatch>.08);
}
TOXAL_TEST(maxwell_cavity_audit_inner_pec_surface_gradient){
 auto m=fem::make_box_mesh_3d(0,3,0,3,0,3,3,3,3).mesh;
 const auto inner=[&](auto i){auto p=m.nodes[i];return p.x>=1&&p.x<=2&&p.y>=1&&p.y<=2&&p.z>=1&&p.z<=2;};
 m.elements.erase(std::remove_if(m.elements.begin(),m.elements.end(),[&](auto e){return std::all_of(e.begin(),e.end(),inner);}),m.elements.end());
 auto mat=assemble_maxwell_cavity_3d(m,std::vector<MaxwellCellMaterial3D>(m.elements.size()));
 auto r=solve_maxwell_cavity_3d(mat,1);TOXAL_REQUIRE(r.converged);
 auto mode=r.modes.front();auto clean=audit_maxwell_cavity_modes_3d(m,mat,std::span(&mode,1));TOXAL_REQUIRE(clean.passed&&clean.boundary_component_gradient_dimension==1);
 for(std::size_t i=0;i<mat.edges.size();++i)mode.edge_field[i]=double(inner(mat.edges[i][1]))-double(inner(mat.edges[i][0]));
 auto a=audit_maxwell_cavity_modes_3d(m,mat,std::span(&mode,1));
 TOXAL_REQUIRE(!a.passed);
 TOXAL_REQUIRE_NEAR(a.modes[0].gradient_mass_fraction,1.,1e-10);
}
TOXAL_TEST(maxwell_cavity_audit_invalid_fields_and_wrong_topology){
 auto m=box();auto mat=assemble_maxwell_cavity_3d(m,std::vector<MaxwellCellMaterial3D>(m.elements.size()));
 auto r=solve_maxwell_cavity_3d(mat,1);auto mode=r.modes.front();
 mode.edge_field.assign(mode.edge_field.size(),0.);bool fail=false;
 try{(void)audit_maxwell_cavity_modes_3d(m,mat,std::span(&mode,1));}catch(const std::invalid_argument&){fail=true;}
 TOXAL_REQUIRE(fail);
}
TOXAL_TEST(maxwell_cavity_audit_detects_broken_curl_gradient_pencil){
 auto m=box();auto mat=assemble_maxwell_cavity_3d(m,std::vector<MaxwellCellMaterial3D>(m.elements.size()));
 auto r=solve_maxwell_cavity_3d(mat,1);
 std::vector<linalg::Triplet> entries;
 mat.stiffness.for_each_nonzero([&](auto i,auto j,double x){entries.push_back({i,j,x});});
 auto g=gradient(m,mat);
 for(std::size_t i=0;i<mat.free_edges.size();++i)if(g[mat.free_edges[i]]!=0){
  entries.push_back({i,i,10.});break;
 }
 mat.stiffness=linalg::CsrMatrix::from_triplets(mat.free_edges.size(),mat.free_edges.size(),entries);
 const auto a=audit_maxwell_cavity_modes_3d(m,mat,r.modes);
 TOXAL_REQUIRE(!a.passed&&a.relative_curl_gradient_defect>1e-3);
}
