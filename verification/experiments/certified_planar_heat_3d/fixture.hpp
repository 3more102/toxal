#pragma once
#include "toxal/physics/certified_planar_heat_3d.hpp"
#include <cmath>
namespace fixtures {
inline toxal::physics::CertifiedPlanarHeatProblem3D coupon(unsigned n,unsigned opt,double loss=0.18,double flux=5e8,bool heterogeneous=false){
 using namespace toxal; physics::CertifiedPlanarHeatProblem3D p;
 const double L=0x1p-20; p.aperture_m2=L*L;p.vacuum_wavelength_m=1.5*L;p.exit_index=1.35;p.irradiance_W_m2=flux;
 p.mesh=fem::make_box_mesh_3d(0,L,0,L,0,L,n,n,n+1).mesh;
 for(std::size_t i=0;i<p.mesh.nodes.size();++i)if(p.mesh.nodes[i].z==0||p.mesh.nodes[i].z==L)p.fixed_nodes.push_back(i);
 for(auto e:p.mesh.elements){double x=0,y=0;for(auto i:e){x+=p.mesh.nodes[i].x/4;y+=p.mesh.nodes[i].y/4;}
  p.conductivity_W_m_K.push_back(heterogeneous?(x+y<L?1.2:3.5):1.7);}
 for(unsigned i=0;i<opt;++i){p.optical_planes_m.push_back(L*i/opt);p.relative_permittivity.emplace_back(i<opt/2?2.25:3.24,i<opt/2?0.:loss);}
 p.optical_planes_m.push_back(L);return p;
}
}
