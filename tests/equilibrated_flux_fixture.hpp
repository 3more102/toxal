#pragma once
#include "toxal/fem/equilibrated_flux_3d.hpp"
#include <algorithm>
namespace equilibrated_flux_fixture {
struct Coupon{toxal::fem::ScalarDiffusion3DProblem p;std::vector<toxal::fem::BoundaryFace3D> dirichlet;};
inline Coupon coupon(unsigned n,double contrast,double source_scale){
 using namespace toxal;const double L=.02;auto box=fem::make_box_mesh_3d(0,L/2,0,L/2,0,L,n,n,2*n);
 Coupon c;c.p.mesh=std::move(box.mesh);c.p.require_anchored_components=true;
 for(auto e:c.p.mesh.elements){double z=0.;for(auto i:e)z+=c.p.mesh.nodes[i].z/4.;bool low=z<L/2;c.p.cell_diffusivity.push_back(low?1.:contrast);c.p.cell_source.push_back(source_scale*(low?1.:.4));}
 for(auto e:box.boundary_faces){
  const auto on=[&](double z){return std::all_of(e.begin(),e.end(),[&](auto i){return c.p.mesh.nodes[i].z==z;});};
  if(on(0.)||on(L)){double T=on(0.)?300.:310.;c.dirichlet.push_back(e);c.p.dirichlet_faces.push_back({e,[T](double,double,double){return T;}});}
 }
 return c;
}
}
