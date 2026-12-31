#include "toxal/physics/scalar_cavity_sensitivity_2d.hpp"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <chrono>
using namespace toxal::optics;using Clock=std::chrono::steady_clock;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path d=argv[1];std::filesystem::create_directories(d);
 std::ofstream s(d/"summary.csv"),nodes(d/"nodes.csv"),cells(d/"cells.csv"),modes(d/"eigenvalues.csv"),proj(d/"projectors.csv"),field(d/"fields.csv"),time(d/"timing.csv");
 for(auto*f:{&s,&nodes,&cells,&modes,&proj,&field,&time})*f<<std::setprecision(17);
 s<<"case,family,N,param,selected,threshold,status,free,group_first,group_last,centroid,centroid_derivative,lambda_derivative,frequency_derivative,gap,residual,orth,projector_defect,mode_derivative_residual,normalization_defect\n";
 nodes<<"case,node,x,y,free\n";cells<<"case,cell,a,b,c,eps,slope\n";modes<<"case,mode,lambda\n";proj<<"case,i,j,P,dP\n";field<<"case,node,u,du\n";time<<"case,seconds\n";
 unsigned id=0;
 auto run=[&](unsigned family,unsigned N,double param,unsigned selected){
  ++id;double aspect=family<2?1.4:1.;auto box=toxal::fem::make_rectangle_mesh_2d(0,aspect*1e-6,0,1e-6,N,N);auto mesh=box.mesh;
  if(family>=3){const auto old=mesh;const size_t n=old.nodes.size();for(auto p:old.nodes){p.x+=3e-6;mesh.nodes.push_back(p);}for(auto t:old.elements){for(auto&i:t)i+=n;mesh.elements.push_back(t);}}
  ScalarCavityProblem2D p{mesh,{}};std::vector<double> slope;
  for(size_t e=0;e<mesh.elements.size();++e){
   const auto t=mesh.elements[e];double x=0,y=0;for(auto i:t){x+=mesh.nodes[i].x/3e-6;y+=mesh.nodes[i].y/3e-6;}
   const bool right=family>=3&&x>2.;if(right)x-=3.;
   double eps=2.,sl=.4;
   if(family==1){eps=1.8+.3*x+.1*y;sl=.3*std::sin(3*x)+.2*std::cos(5*y);}
   if(family==2){sl=.25*std::sin(4*x)+.2*std::cos(3*y);}
   if(family>=3){sl=(right?-.15:.12)+.1*std::sin(4*x+3*y);if(family==4&&right)eps+=2e-5;}
   p.cell_relative_permittivity.push_back(eps+param*sl);slope.push_back(sl);
   cells<<id<<','<<e<<','<<t[0]<<','<<t[1]<<','<<t[2]<<','<<p.cell_relative_permittivity.back()<<','<<sl<<'\n';
  }
  ScalarCavitySensitivityOptions2D o;o.relative_cluster_gap=family==2?.06:.001;
  auto start=Clock::now();auto a=scalar_optical_cavity_sensitivity_2d(p,slope,selected,o);time<<id<<','<<std::chrono::duration<double>(Clock::now()-start).count()<<'\n';
  if(a.status==ScalarCavitySensitivityStatus2D::UnresolvedSpectrum)throw std::runtime_error("unexpected unresolved sensitivity fixture");
  size_t n=a.free_nodes.size();std::vector<bool>free(mesh.nodes.size());for(auto i:a.free_nodes)free[i]=true;
  for(size_t i=0;i<mesh.nodes.size();++i)nodes<<id<<','<<i<<','<<mesh.nodes[i].x<<','<<mesh.nodes[i].y<<','<<free[i]<<'\n';
  s<<id<<','<<family<<','<<N<<','<<param<<','<<selected<<','<<o.relative_cluster_gap<<','<<int(a.status)<<','<<n<<','<<a.cluster_mode_indices.front()<<','<<a.cluster_mode_indices.back()<<','<<a.centroid_scaled_eigenvalue<<','<<a.centroid_derivative<<','<<a.separated_scaled_eigenvalue_derivative.value_or(0.)<<','<<a.separated_frequency_derivative_hz.value_or(0.)<<','<<a.minimum_external_relative_gap<<','<<a.maximum_original_residual<<','<<a.mass_orthogonality_error<<','<<a.projector_derivative_identity_defect<<','<<a.separated_derivative_residual<<','<<a.normalization_derivative_defect<<'\n';
  for(size_t i=0;i<n;++i){modes<<id<<','<<i<<','<<a.scaled_eigenvalues[i]<<'\n';for(size_t j=0;j<n;++j)proj<<id<<','<<i<<','<<j<<','<<a.projector[i*n+j]<<','<<a.projector_derivative[i*n+j]<<'\n';}
  for(size_t i=0;i<a.separated_field.size();++i)field<<id<<','<<i<<','<<a.separated_field[i]<<','<<a.separated_field_derivative[i]<<'\n';
 };
 for(unsigned n:{6,10,14})run(0,n,0.,0);
 for(unsigned n:{6,10,14})for(double t:{-.2,0.,.2})run(1,n,t,1);
 for(unsigned n:{8,12,16})run(2,n,0.,1);
 for(unsigned n:{4,6,8})run(3,n,0.,0);
 for(double t:{-.2,0.,.2})run(4,6,t,0);
 std::cout<<id<<" native scalar cavity sensitivity cases\n";
}
