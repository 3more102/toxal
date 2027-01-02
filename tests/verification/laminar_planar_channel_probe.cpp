#include "toxal/fvm/laminar_planar_channel.hpp"
#include <iostream>
#include <iomanip>
using namespace toxal::fvm;
int main(){
    std::cout<<std::setprecision(17);
    LaminarPlanarChannelProblem p;std::size_t n;
    while(std::cin>>n>>p.channel_height_m>>p.dp_dx_Pa_m>>p.lower_wall_velocity_m_s>>p.upper_wall_velocity_m_s){
        p.dynamic_viscosity_Pa_s.resize(n);
        for(auto& x:p.dynamic_viscosity_Pa_s)std::cin>>x;
        try{
            auto r=solve_laminar_planar_channel(p);
            std::cout<<"PASS";
            for(auto x:r.cell_center_velocity_m_s)std::cout<<','<<x;
            for(auto x:r.cell_average_velocity_m_s)std::cout<<','<<x;
            for(auto x:r.face_velocity_m_s)std::cout<<','<<x;
            for(auto x:r.face_shear_Pa)std::cout<<','<<x;
            std::cout<<','<<r.volume_flow_per_unit_span_m2_s<<','<<r.max_cell_momentum_defect_Pa<<','<<r.signed_global_momentum_defect_Pa<<'\n';
        }catch(const std::exception&){std::cout<<"HOLD\n";}
    }
}
