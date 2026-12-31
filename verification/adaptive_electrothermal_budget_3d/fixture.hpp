#pragma once
#include "toxal/physics/adaptive_stationary_electrothermal_3d.hpp"
#include <array>
#include <cmath>
#include <algorithm>
namespace fixture {
using namespace toxal;
struct Layer {
 double a,b,sigma,k,fe,heat;
 long double e0{},v0{},tf0{},t0{};
 std::array<long double,3> q{};
};
struct Analytic {
 std::array<Layer,3> l;
 explicit Analytic(int kind=0){
  double a=kind?.5:.375,b=kind?.5625:.5;
  l={Layer{0,a,1,1,0,1},Layer{a,b,.07,.12,4,120},Layer{b,1,1,1,0,1}};
  long double R=0,F=0,G=0;
  for(auto z:l){long double h=z.b-z.a;R+=h/z.sigma;G+=(F*h+z.fe*h*h/2)/z.sigma;F+=z.fe*h;}
  F=(-1-G)/R;long double v=0;
  for(auto& z:l){
   long double h=z.b-z.a;z.e0=F;z.v0=v;
   z.q={z.heat+F*F/z.sigma,2*F*z.fe/z.sigma,z.fe*z.fe/z.sigma};
   v-= (F*h+z.fe*h*h/2)/z.sigma;F+=z.fe*h;
  }
  long double RT=0,H=0,J=0;
  for(auto z:l){long double h=z.b-z.a;RT+=h/z.k;J+=(H*h+z.q[0]*h*h/2+z.q[1]*h*h*h/6+z.q[2]*h*h*h*h/12)/z.k;H+=z.q[0]*h+z.q[1]*h*h/2+z.q[2]*h*h*h/3;}
  H=-J/RT;long double t=300;
  for(auto& z:l){long double h=z.b-z.a;z.tf0=H;z.t0=t;t-=(H*h+z.q[0]*h*h/2+z.q[1]*h*h*h/6+z.q[2]*h*h*h*h/12)/z.k;H+=z.q[0]*h+z.q[1]*h*h/2+z.q[2]*h*h*h/3;}
 }
 const Layer& at(double x)const{return x<l[0].b?l[0]:x<l[1].b?l[1]:l[2];}
 double V(double x)const{auto z=at(x);long double h=x-z.a;return static_cast<double>(z.v0-(z.e0*h+z.fe*h*h/2)/z.sigma);}
 double T(double x)const{auto z=at(x);long double h=x-z.a;return static_cast<double>(z.t0-(z.tf0*h+z.q[0]*h*h/2+z.q[1]*h*h*h/6+z.q[2]*h*h*h*h/12)/z.k);}
};
inline physics::Electrothermal3DProblem make(int kind,int refine=1){
 Analytic a(kind);size_t nx=(kind?16:8)*refine,ny=2*refine,nz=2*refine;
 auto box=fem::make_box_mesh_3d(0,1,0,1,0,1,nx,ny,nz);
 physics::Electrothermal3DProblem p;p.electrical.mesh=box.mesh;p.thermal.mesh=box.mesh;
 for(auto tet:box.mesh.elements){double x=0;for(auto i:tet)x+=box.mesh.nodes[i].x/4;auto z=a.at(x);
  p.electrical.cell_diffusivity.push_back(z.sigma);p.thermal.cell_diffusivity.push_back(z.k);
  p.electrical.cell_source.push_back(z.fe);p.thermal.cell_source.push_back(z.heat);}
 for(auto f:box.boundary_faces){
  p.electrical.dirichlet_faces.push_back({f,[a](double x,double,double){return a.V(x);}});
  p.thermal.dirichlet_faces.push_back({f,[a](double x,double,double){return a.T(x);}});
 }
 return p;
}
inline physics::AdaptiveStationaryElectrothermalOptions3D opts(size_t cap,bool partial,size_t max=4){
 physics::AdaptiveStationaryElectrothermalOptions3D o;o.maximum_refinements=max;o.maximum_elements=cap;
 o.allow_budget_limited_marking=partial;o.maximum_budget_probes=128;
 o.electrical.relative_tolerance=.1;o.thermal.relative_tolerance=.1;
 o.electrical.scaling=fem::DiffusionResidualScaling3D::CellwiseScalarEnergy;o.thermal.scaling=o.electrical.scaling;
 return o;
}
inline linalg::SolverOptions solver(){return {10000,1e-11,0,linalg::PreconditionerType::Jacobi};}
}
