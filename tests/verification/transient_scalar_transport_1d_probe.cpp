#include "toxal/fvm/transient_scalar_transport_1d.hpp"
#include <iostream>
#include <iomanip>
using namespace toxal::fvm;
int main(){
    std::cout<<std::setprecision(17);
    TransientScalarTransport1DProblem p;
    std::size_t n;int flux,time;
    while(std::cin>>n>>p.length_m>>p.velocity_m_s>>p.diffusivity_m2_s>>p.duration_s>>p.max_cfl>>flux>>time){
        p.flux=static_cast<ScalarTransportFlux1D>(flux);p.integrator=static_cast<ScalarTransportTime1D>(time);
        p.initial_concentration.resize(n);
        for(auto& x:p.initial_concentration)std::cin>>x;
        try{
            auto r=solve_transient_scalar_transport_1d(p);
            std::cout<<"PASS,"<<r.steps<<','<<r.dt_s<<','<<r.actual_cfl;
            for(auto x:r.concentration)std::cout<<','<<x;
            for(auto x:r.integrated_face_transport_m)std::cout<<','<<x;
            std::cout<<','<<r.mass_drift_m<<','<<r.max_cell_balance_defect_m<<'\n';
        }catch(const std::exception&){std::cout<<"HOLD\n";}
    }
}
