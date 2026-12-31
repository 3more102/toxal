#pragma once
#include "toxal/fem/diffusion_3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"
#include <cmath>
#include <numeric>
using namespace toxal::fem;
struct Scenario{ScalarDiffusion3DProblem p;std::vector<double>w;unsigned mode;};
inline Scenario make_scenario(unsigned n,unsigned mode){
 auto b=make_box_mesh_3d(0,1,0,.5,0,.25,n,n,n);
 Scenario s;s.mode=mode;s.p.mesh=b.mesh;s.w.resize(b.mesh.nodes.size());
 for(std::size_t e=0;e<b.mesh.elements.size();++e){
   const auto&t=b.mesh.elements[e];double x=0;
   for(auto i:t)x+=b.mesh.nodes[i].x/4;
   auto k=mode==1?(x<.5?1.:4.):2.;
   auto q=mode==1?(x<.5?10.:30.):20.;
   s.p.cell_diffusivity.push_back(k);s.p.cell_source.push_back(q);
   const double V=std::abs(evaluate_tetrahedron_p1_physical_gradients_3d(b.mesh,e).signed_jacobian_determinant)/6;
   for(auto i:t)s.w[i]+=V/(4*.125);
 }
 for(auto f:b.boundary_faces){
   bool left=true,right=true;
   for(auto i:f){left&=b.mesh.nodes[i].x==0;right&=b.mesh.nodes[i].x==1;}
   if(left)s.p.dirichlet_faces.push_back({f,[](double,double,double){return 300.;}});
   if(right&&mode!=2)s.p.dirichlet_faces.push_back({f,[](double,double,double){return 310.;}});
   if(right&&mode==2)s.p.robin_faces.push_back({f,[](double,double,double){return 3.;},[](double,double,double){return 310.;}});
 }
 return s;
}
inline toxal::linalg::SolverOptions opts(){
 return {10000,1e-13,1e-12,toxal::linalg::PreconditionerType::IncompleteCholesky0};
}
inline double objective(const std::vector<double>& w,const std::vector<double>& u){
 long double r=0;for(std::size_t i=0;i<w.size();++i)r+=static_cast<long double>(w[i])*u[i];return static_cast<double>(r);
}
