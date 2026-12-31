#include "toxal/physics/maxwell_closed_response_3d.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace toxal::physics;
using C=std::complex<double>;
void req(bool b,const char*m){if(!b)throw std::runtime_error(m);}
int main(){try{
 auto mesh=toxal::fem::make_box_mesh_3d(0,1,0,1,0,1,1,1,1).mesh;
 ClosedMaxwellResponse3D model(mesh,std::vector<MaxwellCellMaterial3D>(mesh.elements.size(),{{2.,0.},1.}));
 const auto& a=model.matrices();req(a.free_edges.size()==1,"one free edge");
 std::vector<C> load(a.edges.size());size_t j=a.free_edges[0];load[j]={1.,.25};
 const double k0=std::sqrt(a.stiffness.at(0,0)/a.mass.at(0,0));
 toxal::linalg::GmresOptions o;o.solver.relative_tolerance=1e-11;o.solver.absolute_tolerance=0;o.restart=20;
 for(double tau:{.001,.02,.5}){
  auto r=model.solve({k0,tau},load,o);
  C exact=load[j]/C(a.stiffness.at(0,0)-k0*k0*a.mass.at(0,0),-tau*k0*k0*a.mass.at(0,0));
  req(r.converged_original&&std::abs(r.field.edge_field[j]-exact)/std::abs(exact)<1e-10,"cancelled real diagonal response");
  req(r.power.source_power>0&&r.power.cell_absorbed_power>0&&r.power.relative_operator_cell_mismatch<1e-10,"passive power");
 }
 auto pm=toxal::fem::make_box_mesh_3d(0,1,0,1,0,1,2,2,2).mesh;
 ClosedMaxwellResponse3D m(pm,std::vector<MaxwellCellMaterial3D>(pm.elements.size(),{{2.,0.},1.}));
 const auto& c=m.matrices();auto ev=solve_maxwell_cavity_3d(c,1);
 req(ev.converged&&!ev.modes.empty(),"modal fixture");
 std::vector<double> u;for(auto id:c.free_edges)u.push_back(ev.modes[0].edge_field[id]);auto mu=c.mass.multiply(u);
 std::vector<C> F(c.edges.size());for(size_t i=0;i<mu.size();i++)F[c.free_edges[i]]=mu[i];
 const double lambda=ev.modes[0].vacuum_wavenumber_squared;
 for(double ratio:{.8,1.,1.2})for(double t:{.01,.2}){
  double k=std::sqrt(lambda)*ratio;
  auto r=m.solve({k,t},F,o);
  C amp=1./C(lambda-k*k,-t*k*k);
  double err=0,den=0;for(size_t i=0;i<u.size();i++){err=std::max(err,std::abs(r.field.edge_field[c.free_edges[i]]-amp*u[i]));den=std::max(den,std::abs(amp*u[i]));}
  req(r.converged_original&&err/den<1e-8,"discrete modal forced response");
 }
 auto cap=o;cap.solver.max_iterations=1;cap.restart=1;F[c.free_edges[0]]+=C(.3,.2);
 auto fail=m.solve({std::sqrt(lambda),.01},F,cap);req(!fail.converged_original,"iteration budget not false convergence");
 bool bad=false;try{(void)m.solve({std::sqrt(lambda),0.},F,o);}catch(const std::invalid_argument&){bad=true;}req(bad,"zero damping rejected");
 bad=false;try{(void)m.solve({std::sqrt(lambda),-.1},F,o);}catch(const std::invalid_argument&){bad=true;}req(bad,"active damping rejected");
 bad=false;try{(void)m.solve({std::sqrt(lambda),.1},std::span<const C>(F.data(),F.size()-1),o);}catch(const std::invalid_argument&){bad=true;}req(bad,"bad load extent");
 std::fill(F.begin(),F.end(),C{});auto z=m.solve({std::sqrt(lambda),.1},F,o);req(z.converged_original&&z.original_relative_residual==0&&z.power.cell_absorbed_power==0,"zero load");
 std::cout<<"14 native damped cavity diagonal/modal/passivity/budget controls passed\n";
}catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}}
