#include "toxal/fvm/steady_scalar_transport_1d.hpp"
#include <iomanip>
#include <iostream>
using namespace toxal::fvm;
int main(){
    std::cout<<std::setprecision(17);
    SteadyScalarTransport1DProblem p;
    int scheme;
    while(std::cin>>p.cells>>p.length_m>>p.velocity_m_s>>p.diffusivity_m2_s>>
                       p.left_concentration>>p.right_concentration>>scheme){
        p.flux=static_cast<ScalarTransportFlux1D>(scheme);
        try {
            auto r=solve_steady_scalar_transport_1d(p);
            std::cout<<"PASS";
            for(auto x:r.concentration)std::cout<<','<<x;
            for(auto f:r.face_flux_m_s)std::cout<<','<<f;
            std::cout<<','<<r.max_cell_balance_defect_m_s<<','<<r.net_outward_flux_m_s<<'\n';
        } catch(const std::exception&) {std::cout<<"HOLD\n";}
    }
}
