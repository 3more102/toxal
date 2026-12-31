#pragma once
#include "toxal/physics/electrothermal_reduced_basis_3d.hpp"
#include <cmath>

namespace electrothermal_reduced_fixture {
using namespace toxal;using namespace physics;
inline ElectrothermalReducedCoupon3D coupon(unsigned n,bool skew=false) {
    constexpr double L=.02;auto box=fem::make_box_mesh_3d(0,L,0,L,0,L,n,n,n);
    if(skew)for(auto& p:box.mesh.nodes)if(p.x>0&&p.x<L&&p.y>0&&p.y<L&&p.z>0&&p.z<L) {
        double amp=.08*L/n;p.x+=amp*std::sin(3*p.y/L);p.y-=amp*std::cos(4*p.z/L);p.z+=amp*std::sin(5*p.x/L);
    }
    ElectrothermalReducedCoupon3D p;p.mesh=box.mesh;
    for(std::size_t i=0;i<box.mesh.nodes.size();++i){
        const double z=box.mesh.nodes[i].z;
        if(z==0||z==L){p.normalized_electrical_constraints.push_back({i,z/L});p.thermal_fixed_nodes.push_back(i);}
    }
    const auto C=box.mesh.elements.size();
    p.electrical_modes_S_m.assign(2,std::vector<double>(C));
    p.thermal_modes_W_m_K.assign(2,std::vector<double>(C));
    p.base_heat_modes_W_m3.assign(2,std::vector<double>(C));
    for(std::size_t i=0;i<C;++i){
        double x=0.,y=0.,z=0.;for(auto j:box.mesh.elements[i]){
            x+=box.mesh.nodes[j].x/(4*L);y+=box.mesh.nodes[j].y/(4*L);z+=box.mesh.nodes[j].z/(4*L);
        }
        p.electrical_modes_S_m[0][i]=2.;p.electrical_modes_S_m[1][i]=.15+1.8*x+.8*z;
        p.thermal_modes_W_m_K[0][i]=1.2;p.thermal_modes_W_m_K[1][i]=.2+1.2*y+.5*z;
        p.base_heat_modes_W_m3[0][i]=1000*(.1+x);p.base_heat_modes_W_m3[1][i]=1500*(.1+y);
    }
    p.min_parameters={{.5,0.},{.5,0.},{0.,0.},0.};
    p.max_parameters={{1.5,1.5},{1.5,1.5},{1.5,1.5},1.};
    return p;
}
inline ElectrothermalReducedParameters3D training_point(unsigned i) {
    const auto q=[&](unsigned k){return ((i*k+3*k)%37)/36.;};
    return {{.5+q(2),1.5*q(3)},{.5+q(5),1.5*q(7)},{1.5*q(11),1.5*q(13)},.2+.8*q(17)};
}
inline ElectrothermalReducedParameters3D heldout_point(unsigned i) {
    const auto q=[&](unsigned k){return ((i*k+7*k+5)%41+.5)/41.;};
    return {{.5+q(3),1.5*q(5)},{.5+q(7),1.5*q(11)},{1.5*q(13),1.5*q(17)},q(19)};
}
inline std::vector<ElectrothermalReducedParameters3D> training(unsigned n=24) {
    std::vector<ElectrothermalReducedParameters3D> p;for(unsigned i=0;i<n;++i)p.push_back(training_point(i));return p;
}
inline ElectrothermalReducedTrainingOptions3D options(std::size_t re=8,std::size_t rt=16) {
    ElectrothermalReducedTrainingOptions3D o;o.maximum_electrical_rank=re;o.maximum_thermal_rank=rt;
    o.electrical_solver=o.thermal_solver={4000,1e-11,1e-16,linalg::PreconditionerType::IncompleteCholesky0};return o;
}
}
