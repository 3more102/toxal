#include "toxal/fvm/transient_scalar_transport_2d.hpp"
#include <iostream>
#include <iomanip>
using namespace toxal::fvm;
int main(){
    std::cout<<std::setprecision(17);
    TransientScalarTransport2DProblem p;int flux,time;
    while(std::cin>>p.nx>>p.ny>>p.width_m>>p.height_m>>p.velocity_x_m_s>>p.velocity_y_m_s>>
        p.diffusivity_x_m2_s>>p.diffusivity_y_m2_s>>p.duration_s>>p.max_cfl>>flux>>time){
        p.flux=static_cast<ScalarTransportFlux1D>(flux);p.integrator=static_cast<ScalarTransportTime1D>(time);
        p.initial_concentration.resize(p.nx*p.ny);
        for(auto& x:p.initial_concentration)std::cin>>x;
        try{
            auto r=solve_transient_scalar_transport_2d(p);
            std::cout<<"PASS,"<<r.steps<<','<<r.dt_s<<','<<r.actual_cfl;
            for(auto v:r.concentration)std::cout<<','<<v;
            for(auto v:r.x_face_transport_m2)std::cout<<','<<v;
            for(auto v:r.y_face_transport_m2)std::cout<<','<<v;
            std::cout<<','<<r.mass_drift_m2<<','<<r.max_cell_balance_defect_m2<<'\n';
        }catch(const std::exception&){std::cout<<"HOLD\n";}
    }
}
