#include "test_framework.hpp"
#include "equilibrated_flux_fixture.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"
#include <cmath>
#include <stdexcept>
using namespace toxal;using namespace toxal::fem;using namespace equilibrated_flux_fixture;
namespace {
auto solve(const Coupon&c){return solve_scalar_diffusion_3d(c.p,{4000,1e-13,1e-18,linalg::PreconditionerType::IncompleteCholesky0});}
}
TOXAL_TEST(equilibrated_flux_source_free_layer_exact_and_interface_continuity){
 auto c=coupon(2,100.,0.);auto u=solve(c);TOXAL_REQUIRE(u.linear_solver.converged);
 auto r=reconstruct_equilibrated_flux_3d(c.p.mesh,c.p.cell_diffusivity,c.p.cell_source,u.values,c.dirichlet);
 TOXAL_REQUIRE(r.graph_solver.converged&&r.balance_pass);
 TOXAL_REQUIRE(r.constitutive_gap_sqrt_W_K<1e-8);
 for(auto f:r.faces)if(!f.second_cell&&!f.dirichlet)TOXAL_REQUIRE(f.equilibrated_flux_W==0.);
 const double expected=-10./(.01+.01/100.);
 for(auto q:r.cells){TOXAL_REQUIRE_NEAR(q.flux_at_centroid_W_m2.z,expected,1e-7);TOXAL_REQUIRE(std::abs(q.slope_W_m3)<1e-6);}
}
TOXAL_TEST(equilibrated_flux_source_conservation_and_tree_repair){
 auto c=coupon(2,10.,2e5);auto u=solve(c);
 auto r=reconstruct_equilibrated_flux_3d(c.p.mesh,c.p.cell_diffusivity,c.p.cell_source,u.values,c.dirichlet);
 TOXAL_REQUIRE(r.graph_solver.converged&&r.balance_pass&&r.constitutive_gap_sqrt_W_K>0.);
 TOXAL_REQUIRE(r.maximum_preliminary_balance_W>r.maximum_final_balance_W*1000.);
 TOXAL_REQUIRE(r.maximum_raw_material_jump_W_m2>0.);
 for(auto q:r.cells)TOXAL_REQUIRE(std::abs(q.balance_defect_W)<1e-12);
 EquilibratedFluxOptions3D o;o.graph_solver.max_iterations=1;
 auto incomplete=reconstruct_equilibrated_flux_3d(c.p.mesh,c.p.cell_diffusivity,c.p.cell_source,u.values,c.dirichlet,o);
 TOXAL_REQUIRE(!incomplete.graph_solver.converged&&incomplete.balance_pass);
}
TOXAL_TEST(equilibrated_flux_rejects_invalid_face_and_unanchored_volume){
 auto c=coupon(1,2.,0.);auto u=solve(c);auto faces=c.dirichlet;faces.push_back(faces.front());
 bool rejected=false;try{(void)reconstruct_equilibrated_flux_3d(c.p.mesh,c.p.cell_diffusivity,c.p.cell_source,u.values,faces);}catch(const std::invalid_argument&){rejected=true;}TOXAL_REQUIRE(rejected);
 auto m=c.p.mesh;auto other=c.p.mesh;const auto offset=m.nodes.size();
 for(auto p:other.nodes){p.x+=1.;m.nodes.push_back(p);}
 for(auto e:other.elements){for(auto&i:e)i+=offset;m.elements.push_back(e);}
 auto k=c.p.cell_diffusivity,f=c.p.cell_source,x=u.values;k.insert(k.end(),c.p.cell_diffusivity.begin(),c.p.cell_diffusivity.end());f.insert(f.end(),c.p.cell_source.begin(),c.p.cell_source.end());x.insert(x.end(),u.values.begin(),u.values.end());
 rejected=false;try{(void)reconstruct_equilibrated_flux_3d(m,k,f,x,c.dirichlet);}catch(const std::invalid_argument&){rejected=true;}TOXAL_REQUIRE(rejected);
}
TOXAL_TEST(equilibrated_flux_layered_analytic_energy_and_quadratic_gap){
 auto c=coupon(2,1000.,2e5);auto u=solve(c);
 auto r=reconstruct_equilibrated_flux_3d(c.p.mesh,c.p.cell_diffusivity,c.p.cell_source,u.values,c.dirichlet);
 TOXAL_REQUIRE(r.balance_pass&&r.graph_solver.converged);
 const auto raw=evaluate_p1_tetrahedral_flux_3d(c.p,u.values);
 const double d=.01,f0=2e5,f1=.4*f0,C=1000.;
 const double q0=(-10.-f0*d*d/2-(f0*d*d+f1*d*d/2)/C)/(d+d/C);
 const double A=.5854101966249685,B=.1381966011250105;
 double true2=0.,rec2=0.;
 for(std::size_t i=0;i<c.p.mesh.elements.size();++i){
  const auto e=c.p.mesh.elements[i];const auto rc=r.cells[i];
  const auto g=evaluate_tetrahedron_p1_physical_gradients_3d(c.p.mesh,i);
  const double V=std::abs(g.signed_jacobian_determinant)/6.;
  for(unsigned j=0;j<4;++j){
   Point3D q{};for(unsigned k=0;k<4;++k){auto p=c.p.mesh.nodes[e[k]];const double w=j==k?A:B;q.x+=w*p.x;q.y+=w*p.y;q.z+=w*p.z;}
   const double qt=q.z<=d?q0+f0*q.z:q0+f0*d+f1*(q.z-d);
   const auto a=raw[i].flux;
   true2+=V/(4*c.p.cell_diffusivity[i])*(a.x*a.x+a.y*a.y+(a.z-qt)*(a.z-qt));
   const double rx=rc.flux_at_centroid_W_m2.x+rc.slope_W_m3*(q.x-rc.centroid_m.x),
    ry=rc.flux_at_centroid_W_m2.y+rc.slope_W_m3*(q.y-rc.centroid_m.y),
    rz=rc.flux_at_centroid_W_m2.z+rc.slope_W_m3*(q.z-rc.centroid_m.z);
   rec2+=V/(4*c.p.cell_diffusivity[i])*(rx*rx+ry*ry+(rz-qt)*(rz-qt));
  }
 }
 const double gap2=r.constitutive_gap_sqrt_W_K*r.constitutive_gap_sqrt_W_K;
 TOXAL_REQUIRE(gap2>=true2&&true2>0.);
 TOXAL_REQUIRE_NEAR(gap2,true2+rec2,1e-9);
}
