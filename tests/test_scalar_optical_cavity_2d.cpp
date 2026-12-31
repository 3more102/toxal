#include "toxal/physics/scalar_optical_cavity_2d.hpp"
#include <iostream>
#include <cmath>
#include <numbers>
#include <stdexcept>
using namespace toxal::optics;
void req(bool a,const char*m){if(!a)throw std::runtime_error(m);}
ScalarCavityProblem2D rect(double L,int n,double eps=2.){
 auto m=toxal::fem::make_rectangle_mesh_2d(0,L,0,L,n,n).mesh;
 return {m,std::vector<double>(m.elements.size(),eps)};
}
int main(){try{
 toxal::linalg::SparseSymmetricEigenOptions o;o.max_modes=4;o.max_subspace=80;
 double previous=0,lambda_ref=std::numbers::pi*std::numbers::pi;
 for(int n:{8,16,24}){
  auto p=rect(1e-6,n);auto r=solve_scalar_optical_cavity_2d(p,o);
  req(r.converged&&r.modes.size()==4,"qualified modes");
  req(r.modes[0].scaled_eigenvalue>lambda_ref,"conforming upper bound");
  if(previous>0)req(r.modes[0].scaled_eigenvalue<previous,"mesh convergence");
  previous=r.modes[0].scaled_eigenvalue;
  req(r.maximum_mass_orthogonality_error<1e-10,"mass orthogonality");
  for(auto&m:r.modes){req(m.relative_original_residual<1e-8,"true residual");for(size_t i=0;i<p.mesh.nodes.size();i++){auto a=p.mesh.nodes[i];if(a.x==0||a.y==0||a.x==1e-6||a.y==1e-6)req(m.nodal_field[i]==0,"explicit exterior Dirichlet");}}
 }
 auto a=solve_scalar_optical_cavity_2d(rect(1e-9,8),o),b=solve_scalar_optical_cavity_2d(rect(1e-3,8),o);
 req(a.converged&&b.converged&&std::abs(a.modes[0].scaled_eigenvalue-b.modes[0].scaled_eigenvalue)<1e-10,"dimensionless scale invariance");
 req(std::abs(a.modes[0].frequency_hz/b.modes[0].frequency_hz/1e6-1)<1e-10,"physical inverse scale");
 auto lo=rect(1e-6,8,1.),hi=rect(1e-6,8,4.);
 auto l=solve_scalar_optical_cavity_2d(lo,o),h=solve_scalar_optical_cavity_2d(hi,o);
 req(std::abs(l.modes[0].frequency_hz/h.modes[0].frequency_hz-2)<1e-10,"epsilon scaling");
 auto cap=o;cap.max_subspace=4;auto lim=solve_scalar_optical_cavity_2d(rect(1e-6,12),cap);
 req(!lim.converged,"projection limit remains nonconverged");
 bool rejected=false;try{auto p=rect(1e-6,1);(void)solve_scalar_optical_cavity_2d(p,o);}catch(const std::invalid_argument&){rejected=true;}req(rejected,"no interior dofs");
 rejected=false;try{auto p=rect(1e-6,8);p.cell_relative_permittivity[0]=-1;(void)solve_scalar_optical_cavity_2d(p,o);}catch(const std::invalid_argument&){rejected=true;}req(rejected,"negative material");
 rejected=false;try{auto p=rect(1e-6,8);p.cell_relative_permittivity.pop_back();(void)solve_scalar_optical_cavity_2d(p,o);}catch(const std::invalid_argument&){rejected=true;}req(rejected,"missing material");
 rejected=false;try{auto p=rect(1e-6,8);p.mesh.elements.push_back(p.mesh.elements[0]);(void)solve_scalar_optical_cavity_2d(p,o);}catch(const std::invalid_argument&){rejected=true;}req(rejected,"duplicate triangle");

 auto dual=rect(1e-6,8);
 auto copy=dual.mesh;size_t offset=copy.nodes.size();
 for(auto p:copy.nodes)dual.mesh.nodes.push_back({p.x+2e-6,p.y});
 for(auto t:copy.elements){for(auto& j:t)j+=offset;dual.mesh.elements.push_back(t);}
 auto e2=dual.cell_relative_permittivity;dual.cell_relative_permittivity.insert(dual.cell_relative_permittivity.end(),e2.begin(),e2.end());
 auto split=solve_scalar_optical_cavity_2d(dual,o);
 req(split.converged&&split.modes.size()==4&&*split.modes[0].relative_gap_to_next<1e-10,"disconnected repeated cluster");
 ScalarCavityProblem2D pinch{{{{0,0},{1,0},{0,1},{-1,0},{0,-1}},{{0,1,2},{0,3,4}}},{1.,1.}};
 rejected=false;try{(void)assemble_scalar_optical_cavity_2d(pinch);}catch(const std::invalid_argument&){rejected=true;}req(rejected,"boundary pinch is not manifold");
 rejected=false;try{auto bad=o;bad.max_modes=0;(void)solve_scalar_optical_cavity_2d(rect(1e-6,8),bad);}catch(const std::invalid_argument&){rejected=true;}req(rejected,"zero mode count");
 std::cout<<"13 scalar cavity native mesh, scale, cluster, residual, capacity and rejection controls passed\n";
}catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}}
