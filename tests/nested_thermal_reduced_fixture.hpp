#pragma once
#include "toxal/physics/thermal_reduced_basis_3d.hpp"
#include <algorithm>
#include <cmath>
namespace nested_thermal_fixture {
using namespace toxal;using namespace physics;
struct Fixture{ThermalAffineCoupon3D coupon;std::vector<fem::BoundaryFace3D> faces;};
inline Fixture fixture(unsigned n,int kind){
 auto m=fem::make_box_mesh_3d(0,1,0,.6,0,.5,n,n,n);
 Fixture out;auto& c=out.coupon;c.mesh=std::move(m.mesh);
 for(size_t i=0;i<c.mesh.nodes.size();++i){const double x=c.mesh.nodes[i].x;if(x==0||x==1)c.fixed_nodes.push_back(i);}
 for(auto f:m.boundary_faces){const auto x=c.mesh.nodes[f[0]].x;if((x==0||x==1)&&c.mesh.nodes[f[1]].x==x&&c.mesh.nodes[f[2]].x==x)out.faces.push_back(f);}
 if(kind)for(auto& p:c.mesh.nodes)if(p.x>0&&p.x<1&&p.y>0&&p.y<.6&&p.z>0&&p.z<.5){
   p.x+=.012*std::sin(4*p.y+2*p.z);p.y+=.008*std::cos(3*p.x);p.z+=.005*std::sin(5*p.x);
 }
 c.conductivity_modes_W_m_K.assign(2,std::vector<double>(c.mesh.elements.size()));
 c.source_modes_W_m3.assign(2,std::vector<double>(c.mesh.elements.size()));
 for(size_t i=0;i<c.mesh.elements.size();++i){
  double x=0,y=0,z=0;for(auto j:c.mesh.elements[i]){auto p=c.mesh.nodes[j];x+=p.x/4;y+=p.y/4;z+=p.z/4;}
  c.conductivity_modes_W_m_K[0][i]=1.;
  c.conductivity_modes_W_m_K[1][i]=kind?(.05+4*x+2*y+z):(.4+1.1*x);
  c.source_modes_W_m3[0][i]=x<.5?1.:.05;
  c.source_modes_W_m3[1][i]=x>=.5?1.:.05;
 }
 c.min_parameters={{.5,0.},{0.,0.}};c.max_parameters={{2.,2.},{2.,2.}};
 return out;
}
inline std::vector<ThermalAffineParameters3D> seeds(){return {{{1.,.6},{1.,.1}},{{1.,.6},{.1,1.}}};}
inline std::vector<ThermalAffineParameters3D> candidates(){return {
 {{1.,.05},{1.,.1}},{{1.,.05},{.1,1.}},{{1.,.3},{1.,.6}},{{1.,.7},{.6,1.}},
 {{1.,1.2},{1.,.1}},{{1.,1.2},{.1,1.}},{{1.,2.},{1.,.2}},{{1.,2.},{.2,1.}},
 {{1.,.9},{.4,.7}},{{1.,.6},{0.,0.}}};}
inline std::vector<ThermalAffineParameters3D> heldout(){return {
 {{.7,.12},{.45,1.2}},{{1.4,.8},{1.1,.34}},{{1.,1.6},{.69,.57}},{{1.8,.15},{.3,1.6}}};}
inline NestedThermalReducedOptions3D options(){
 NestedThermalReducedOptions3D o;o.coarse_training.maximum_rank=2;o.fine_training.maximum_rank=12;
 o.coarse_training.full_solver=o.fine_training.full_solver={4000,1e-12,1e-16,linalg::PreconditionerType::IncompleteCholesky0};
 o.training_residual.relative_residual_tolerance=.01;o.training_residual.absolute_residual_tolerance_W=1e-13;
 o.maximum_fine_solves=8;return o;
}
}
