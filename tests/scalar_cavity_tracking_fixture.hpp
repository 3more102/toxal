#pragma once
#include "toxal/physics/scalar_cavity_tracking_2d.hpp"
#include <cmath>
namespace scalar_tracking_fixture {
inline toxal::optics::ScalarCavityProblem2D square(unsigned n,double perturb,double L=1e-6,double theta=0.){
 using namespace toxal;optics::ScalarCavityProblem2D p;
 for(unsigned y=0;y<=n;++y)for(unsigned x=0;x<=n;++x)p.mesh.nodes.push_back({L*x/n,L*y/n});
 for(unsigned y=0;y<n;++y)for(unsigned x=0;x<n;++x){
  std::size_t a=y*(n+1)+x,b=a+1,c=a+n+2,d=a+n+1,v=p.mesh.nodes.size();
  p.mesh.nodes.push_back({L*(x+.5)/n,L*(y+.5)/n});
  for(auto e:{fem::Triangle2D{a,b,v},fem::Triangle2D{b,c,v},fem::Triangle2D{c,d,v},fem::Triangle2D{d,a,v}}){
   p.mesh.elements.push_back(e);double px=0,py=0;for(auto i:e){px+=(p.mesh.nodes[i].x/L-.5)/3;py+=(p.mesh.nodes[i].y/L-.5)/3;}
   p.cell_relative_permittivity.push_back(2.5+perturb*((px*px-py*py)*std::cos(2*theta)+2*px*py*std::sin(2*theta)));
  }
 }
 return p;
}
inline toxal::optics::ScalarCavityResult2D solve(const toxal::optics::ScalarCavityProblem2D&p,std::size_t modes=6){
 toxal::linalg::SparseSymmetricEigenOptions o;o.max_modes=modes;o.max_subspace=256;o.relative_tolerance=1e-10;o.mass_solve_relative_tolerance=1e-13;
 return toxal::optics::solve_scalar_optical_cavity_2d(p,o);
}
inline void rotate(toxal::optics::ScalarCavityResult2D&r,unsigned i,double angle){
 auto a=r.modes[i].nodal_field,b=r.modes[i+1].nodal_field;
 for(std::size_t k=0;k<a.size();++k){r.modes[i].nodal_field[k]=std::cos(angle)*a[k]+std::sin(angle)*b[k];r.modes[i+1].nodal_field[k]=-std::sin(angle)*a[k]+std::cos(angle)*b[k];}
}
}
