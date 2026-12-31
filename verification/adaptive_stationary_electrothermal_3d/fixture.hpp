#pragma once
#include "toxal/physics/adaptive_stationary_electrothermal_3d.hpp"
#include <array>
#include <cmath>
namespace fixture {
inline double V(double x){return x*(4.25+x*(-6.25+x*(4-x)));}
inline double dV(double x){return 4.25+x*(-12.5+x*(12-4*x));}
inline double T(double x){
 constexpr std::array<double,4> d{4.25,-12.5,12,-4};
 std::array<double,7> c{};for(size_t i=0;i<4;i++)for(size_t j=0;j<4;j++)c[i+j]+=d[i]*d[j];
 c[0]+=4;c[4]+=400;double t=300;
 for(size_t m=0;m<c.size();m++)t+=c[m]*(x-std::pow(x,double(m+2)))/double((m+1)*(m+2));
 return t;
}
inline toxal::physics::Electrothermal3DProblem make(int n){
 using namespace toxal;
 auto box=fem::make_box_mesh_3d(0,1,0,1,0,1,n,n,n);
 physics::Electrothermal3DProblem p;p.electrical.mesh=box.mesh;p.thermal.mesh=box.mesh;
 p.electrical.cell_diffusivity.assign(box.mesh.elements.size(),1.);p.thermal.cell_diffusivity.assign(box.mesh.elements.size(),1.);
 p.electrical.cell_source.assign(box.mesh.elements.size(),.5);p.thermal.cell_source.assign(box.mesh.elements.size(),4.);
 p.electrical.source=[](double x,double,double){return 12*(1-x)*(1-x);};
 p.thermal.source=[](double x,double,double){return 400*x*x*x*x;};
 for(auto f:box.boundary_faces){p.electrical.dirichlet_faces.push_back({f,[](double x,double,double){return V(x);}});p.thermal.dirichlet_faces.push_back({f,[](double x,double,double){return T(x);}});}
 return p;
}
inline toxal::linalg::SolverOptions solver(){
 toxal::linalg::SolverOptions o;o.relative_tolerance=1e-12;o.absolute_tolerance=0;o.preconditioner=toxal::linalg::PreconditionerType::Jacobi;o.max_iterations=5000;return o;
}
}
