#pragma once
#include "toxal/fem/thermal_layout_optimization_3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"
#include <algorithm>
#include <cmath>
using namespace toxal::fem;
struct LayoutFixture{ScalarDiffusion3DProblem p;std::vector<double>w;ThermalLayoutOptimizationOptions3D layout;};
inline LayoutFixture fixture(unsigned n,unsigned mode){
 auto b=make_box_mesh_3d(0,1,0,.5,0,.25,n,n,n);
 LayoutFixture f;f.p.mesh=b.mesh;f.w.resize(b.mesh.nodes.size());
 f.layout.low_conductivity=1;f.layout.high_conductivity=8;f.layout.material_volume_fraction=.5;
 f.layout.max_iterations=50;f.layout.projected_tolerance=1e-5;f.layout.record_trial_designs=true;
 for(std::size_t e=0;e<b.mesh.elements.size();++e){
  auto t=b.mesh.elements[e];double x=0,y=0,z=0;
  for(auto i:t){x+=b.mesh.nodes[i].x/4;y+=b.mesh.nodes[i].y/4;z+=b.mesh.nodes[i].z/4;}
  // Uniform source for the stripe reference; a fixed asymmetric volumetric
  // source for per-cell design, never a variable heater location.
  f.p.cell_source.push_back(mode==0?20.:5.+40.*std::exp(-30*((x-.8)*(x-.8)+(y-.34)*(y-.34)+(z-.13)*(z-.13))));
  if(mode!=2)f.layout.cell_groups.push_back(std::min<std::size_t>(n-1,static_cast<std::size_t>(x*n)));
  double v=std::abs(evaluate_tetrahedron_p1_physical_gradients_3d(b.mesh,e).signed_jacobian_determinant)/6;
  for(auto i:t)f.w[i]+=v/(4*.125);
 }
 for(auto face:b.boundary_faces){
  bool left=true;for(auto i:face)left&=b.mesh.nodes[i].x==0;
  if(left)f.p.dirichlet_faces.push_back({face,[](double,double,double){return 300.;}});
 }
 return f;
}
inline toxal::linalg::SolverOptions solver_opts(){
 return {10000,1e-13,1e-12,toxal::linalg::PreconditionerType::IncompleteCholesky0};
}
