#include "toxal/physics/maxwell_closed_response_3d.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <iostream>
using namespace toxal::physics;using C=std::complex<double>;
using Clock=std::chrono::steady_clock;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::create_directories(argv[1]);std::string d=argv[1];
 std::ofstream ss(d+"/summary.csv"),mat(d+"/matrix.csv"),field(d+"/fields.csv"),geo(d+"/nodes.csv"),el(d+"/cells.csv"),edges(d+"/edges.csv"),cost(d+"/timing.csv");
 for(auto* f:{&ss,&mat,&field,&geo,&el,&edges,&cost})*f<<std::setprecision(17);
 ss<<"case,family,N,frequency,loss,steps,residual,diag_dual,dual_lower,dual_upper,dmin,coef_bound,m_bound,km_bound,iter_re,iter_im\n";
 mat<<"family,matrix,row,col,value\n";field<<"case,i,load_re,load_im,trial_re,trial_im,expected_re,expected_im\n";
 geo<<"family,i,x,y,z\n";el<<"family,i,a,b,c,d,eps,mu\n";edges<<"family,i,u,v\n";cost<<"case,seconds\n";
 size_t id=0;
 for(unsigned family=0;family<4;++family){
 const unsigned N=family==0?1:family+1;
 auto mesh=toxal::fem::make_box_mesh_3d(0,1,0,1,0,1,N,N,N).mesh;
 if(family>1)for(auto& p:mesh.nodes){p.x+=.17*p.y+.08*p.z;p.y+=.12*p.z;p.z*=.82;}
 std::vector<MaxwellCellMaterial3D> materials(mesh.elements.size());
 for(size_t j=0;j<materials.size();++j)materials[j]={{family>1?1.5+.75*(j%4):2.,0.},family>1?1.+.1*(j%3):1.};
 ClosedMaxwellResponse3D m(mesh,materials);
 const auto&a=m.matrices();size_t n=a.free_edges.size();
 for(size_t i=0;i<mesh.nodes.size();++i){const auto p=mesh.nodes[i];geo<<family<<','<<i<<','<<p.x<<','<<p.y<<','<<p.z<<'\n';}
 for(size_t i=0;i<mesh.elements.size();++i){el<<family<<','<<i;for(auto j:mesh.elements[i])el<<','<<j;el<<','<<materials[i].relative_permittivity.real()<<','<<materials[i].relative_permeability<<'\n';}
 for(size_t i=0;i<n;++i){const auto e=a.edges[a.free_edges[i]];edges<<family<<','<<i<<','<<e[0]<<','<<e[1]<<'\n';}
 for(auto [name,A]:{std::pair{"K",&a.stiffness},std::pair{"M",&a.mass}})A->for_each_nonzero([&](size_t i,size_t j,double v){mat<<family<<','<<name<<','<<i<<','<<j<<','<<v<<'\n';});
 std::vector<C> exact(n),err(n),b(n),load(a.edges.size()),trial(a.edges.size());
 double lambda=a.stiffness.at(0,0)/a.mass.at(0,0);
 if(family<2){auto eig=solve_maxwell_cavity_3d(a,1);if(!eig.converged||eig.modes.empty())return 3;lambda=eig.modes[0].vacuum_wavenumber_squared;
 for(size_t i=0;i<n;++i){exact[i]=C(1,.3)*eig.modes[0].edge_field[a.free_edges[i]];err[i]=C(.01,.005)*eig.modes[0].edge_field[a.free_edges[i]];}}
 else for(size_t i=0;i<n;++i){exact[i]={std::sin(.3*(i+1)),std::cos(.5*(i+1))};err[i]=.01*C(std::cos(.2*(i+1)),std::sin(.42*(i+1)));}
 for(double ratio:{.8,1.,1.2})for(double tau:{.001,.1,5.}){
  double k=std::sqrt(lambda)*ratio;b.assign(n,C{});
  a.stiffness.for_each_nonzero([&](size_t i,size_t j,double v){b[i]+=v*exact[j];});
  a.mass.for_each_nonzero([&](size_t i,size_t j,double v){b[i]-=C(k*k,tau*k*k)*v*exact[j];});
  for(size_t i=0;i<n;++i){load[a.free_edges[i]]=b[i];trial[a.free_edges[i]]=exact[i]+err[i];}
  for(size_t steps:{0,1,5,100}){
   ++id;const auto start=Clock::now();auto r=m.audit_error_bound({k,tau},load,trial,{steps});double time=std::chrono::duration<double>(Clock::now()-start).count();
   ss<<id<<','<<family<<','<<N<<','<<k<<','<<tau<<','<<steps<<','<<r.residual_euclidean<<','<<r.residual_mass_dual_upper_diagonal<<','<<r.residual_mass_dual_lower<<','<<r.residual_mass_dual_upper<<','<<r.minimum_mass_diagonal_lower<<','<<r.coefficient_error_upper<<','<<r.weighted_electric_l2_error_upper<<','<<r.weighted_curl_plus_mass_error_upper<<','<<r.real_mass_iterations<<','<<r.imag_mass_iterations<<'\n';
   cost<<id<<','<<time<<'\n';
   if(steps==0)for(size_t i=0;i<n;++i)field<<id<<','<<i<<','<<b[i].real()<<','<<b[i].imag()<<','<<trial[a.free_edges[i]].real()<<','<<trial[a.free_edges[i]].imag()<<','<<exact[i].real()<<','<<exact[i].imag()<<'\n';
  }
 }
 }
 std::cout<<id<<" passive discrete frequency residual bounds\n";
}
