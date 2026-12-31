#include "toxal/physics/scalar_optical_cavity_2d.hpp"
#include <iostream>
#include <iomanip>
#include <chrono>
#include <cmath>
using namespace toxal::optics;
int main(int argc,char**){
 std::cout<<std::setprecision(17);
 int id=0;
 auto run=[&](int kind,double L,int nx,int ny,double aspect){
  auto mesh=toxal::fem::make_rectangle_mesh_2d(0,L*aspect,0,L,nx,ny).mesh;
  std::vector<double> eps;
  for(auto c:mesh.elements){double x=0,y=0;for(auto j:c){x+=mesh.nodes[j].x/3;y+=mesh.nodes[j].y/3;}
   double e=2.;
   if(kind==1)e=x<.5*L*aspect?1.2:4.;
   if(kind==2)e=std::abs(x/L-.5*aspect)<.25*aspect&&std::abs(y/L-.5)<.25?3.5:1.3;
   eps.push_back(e);
  }
  if(kind==3){
   auto second=mesh;size_t n=mesh.nodes.size();
   for(auto p:second.nodes)mesh.nodes.push_back({p.x+2*L,p.y});
   for(auto t:second.elements){for(auto& j:t)j+=n;mesh.elements.push_back(t);}
   auto e2=eps;eps.insert(eps.end(),e2.begin(),e2.end());
  }
  ScalarCavityProblem2D p{mesh,eps};
  toxal::linalg::SparseSymmetricEigenOptions o;o.max_modes=4;o.max_subspace=100;o.relative_tolerance=1e-8;
  auto start=std::chrono::steady_clock::now();
  auto r=solve_scalar_optical_cavity_2d(p,o);
  auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  if(argc>1){std::cout<<id<<","<<r.free_nodes<<","<<r.subspace_dimension<<","<<r.operator_applications<<","<<r.linear_iterations<<","<<elapsed<<"\n";id++;return;}
  auto a=assemble_scalar_optical_cavity_2d(p);
  std::cout<<"R,"<<id<<","<<kind<<","<<L<<","<<nx<<","<<ny<<","<<aspect<<","<<a.length_scale_m<<","<<mesh.nodes.size()<<","<<mesh.elements.size()<<","<<r.free_nodes<<","<<r.converged<<","<<r.subspace_dimension<<","<<r.operator_applications<<","<<r.linear_iterations<<","<<r.maximum_mass_orthogonality_error<<"\n";
  for(size_t i=0;i<mesh.nodes.size();i++)std::cout<<"N,"<<id<<","<<i<<","<<mesh.nodes[i].x<<","<<mesh.nodes[i].y<<"\n";
  for(size_t i=0;i<mesh.elements.size();i++){auto t=mesh.elements[i];std::cout<<"T,"<<id<<","<<i<<","<<t[0]<<","<<t[1]<<","<<t[2]<<","<<eps[i]<<"\n";}
  for(size_t i=0;i<a.free_nodes.size();i++)std::cout<<"F,"<<id<<","<<i<<","<<a.free_nodes[i]<<"\n";
  a.stiffness.for_each_nonzero([&](size_t i,size_t j,double v){std::cout<<"K,"<<id<<","<<i<<","<<j<<","<<v<<"\n";});
  a.mass.for_each_nonzero([&](size_t i,size_t j,double v){std::cout<<"M,"<<id<<","<<i<<","<<j<<","<<v<<"\n";});
  for(size_t j=0;j<r.modes.size();j++){
   auto& z=r.modes[j];
   std::cout<<"E,"<<id<<","<<j<<","<<z.scaled_eigenvalue<<","<<z.vacuum_wavenumber_per_m<<","<<z.frequency_hz<<","<<z.relative_original_residual<<",";if(z.relative_gap_to_next)std::cout<<*z.relative_gap_to_next;else std::cout<<"NA";std::cout<<"\n";
   for(size_t i=0;i<z.nodal_field.size();i++)std::cout<<"V,"<<id<<","<<j<<","<<i<<","<<z.nodal_field[i]<<"\n";
  }
  id++;
 };
 for(int n:{8,12,16,24,32})run(0,1e-6,n,n,1.);
 for(int n:{8,16,24})run(0,1e-6,n,n,1.4);
 for(int kind:{1,2})for(int n:{8,16,24})run(kind,1e-6,n,n,1.4);
 for(double L:{1e-9,1e-3,1.})run(0,L,8,8,1.);
 for(int n:{8,12})run(3,1e-6,n,n,1.);
}
