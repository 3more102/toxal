#include "toxal/fvm/periodic_velocity_projection_2d.hpp"
#include <iomanip>
#include <iostream>
using namespace toxal::fvm;
int main(){
    std::cout<<std::setprecision(17);PeriodicVelocityProjection2DProblem p;
    while(std::cin>>p.nx>>p.ny>>p.width_m>>p.height_m){
        const auto n=p.nx*p.ny;p.x_velocity_m_s.resize(n);p.y_velocity_m_s.resize(n);
        for(auto& x:p.x_velocity_m_s)std::cin>>x;
        for(auto& y:p.y_velocity_m_s)std::cin>>y;
        try{
            const auto r=project_periodic_velocity_2d(p);
            std::cout<<"PASS";
            for(auto x:r.x_velocity_m_s)std::cout<<','<<x;
            for(auto y:r.y_velocity_m_s)std::cout<<','<<y;
            for(auto z:r.potential_m2_s)std::cout<<','<<z;
            std::cout<<','<<r.divergence_before_rms_s_inv<<','<<r.divergence_after_rms_s_inv<<','<<r.divergence_after_max_s_inv
                <<','<<r.x_mean_drift_m_s<<','<<r.y_mean_drift_m_s<<','<<r.potential_mean_m2_s
                <<','<<r.energy_before<<','<<r.energy_after<<','<<r.correction_energy
                <<','<<r.orthogonality_defect<<','<<r.energy_balance_defect<<','<<r.max_gradient_consistency_m_s<<'\n';
        }catch(const std::exception&){std::cout<<"HOLD\n";}
    }
}
