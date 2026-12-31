#pragma once
#include "toxal/physics/linear_elasticity_3d.hpp"
#include <cmath>
#include <array>
#include <vector>
namespace case119 {
using namespace toxal::physics;
using namespace toxal::fem;
inline constexpr double eps=0.01;
struct Scenario{LinearElasticity3DProblem p;double scale;std::vector<std::array<bool,3>> fixed;};
inline Scenario make(unsigned n,int exponent,double nu,bool partial,bool reverse=false,bool traction=true){
 const double s=std::ldexp(1.,exponent);
 auto box=make_box_mesh_3d(0,s,0,s/2,0,s/4,n,n,n);
 Scenario c; c.scale=s;c.p.mesh=box.mesh;c.p.cell_materials.assign(box.mesh.elements.size(),{2000/s,nu});
 c.p.recover_nodal_force_residual=true;
 c.fixed.resize(box.mesh.nodes.size());
 if(reverse)for(auto&t:c.p.mesh.elements)std::swap(t[0],t[1]);
 for(std::size_t i=0;i<c.p.mesh.nodes.size();++i){
  auto p=c.p.mesh.nodes[i];if(p.x!=0)continue;
  std::array<bool,3>a{true,!partial,!partial};
  if(partial&&p.y==0&&p.z==0)a={true,true,true};
  else if(partial&&p.y==s/2&&p.z==0)a={true,false,true};
  c.fixed[i]=a;c.p.prescribed_displacements.push_back({i,{0,-nu*eps*p.y,-nu*eps*p.z},a});
 }
 if(traction)for(const auto&f:box.boundary_faces){
  if(c.p.mesh.nodes[f[0]].x==s&&c.p.mesh.nodes[f[1]].x==s&&c.p.mesh.nodes[f[2]].x==s)
   c.p.face_tractions.push_back({f,{2000/s*eps,0,0}});
 }
 return c;
}
inline toxal::linalg::SolverOptions options(){
 toxal::linalg::SolverOptions o;o.max_iterations=10000;o.relative_tolerance=1e-12;o.absolute_tolerance=0;o.preconditioner=toxal::linalg::PreconditionerType::Jacobi;return o;
}
}
