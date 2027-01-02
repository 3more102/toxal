#include "toxal/fvm/steady_heat_2d.hpp"
#include "toxal/fvm/steady_heat_3d.hpp"
#include <array>
#include <iostream>
#include <iomanip>
#include <cmath>
using namespace toxal::fvm;
int main() {
    std::cout << std::setprecision(17);
    int dim,anchor,pos,neg,exp;
    double source,temp;
    while(std::cin>>dim>>anchor>>pos>>neg>>exp>>source>>temp) {
        double v=std::ldexp(1.0,exp);
        try {
            auto print=[](const auto& r){
                if (!r.linear_solver.converged) {std::cout<<"HOLD\n"; return;}
                std::cout<<r.linear_solver.solution[0]<<','<<r.generated_heat_W<<','
                    <<r.outward_heat_W<<','<<r.signed_balance_defect_W<<','
                    <<r.max_cell_balance_defect_W<<'\n';
            };
            if(dim==2){
                SteadyHeat2DProblem p;
                p.nx=p.ny=1;p.width_m=p.height_m=p.depth_m=1;
                p.conductivity_W_m_K={1};p.source_W_m3={source};
                p.boundary[anchor]={HeatBoundaryKind::Temperature,[=](double,double){return temp;},0};
                p.boundary[pos]={HeatBoundaryKind::OutwardFlux,[=](double,double){return v;},0};
                p.boundary[neg]={HeatBoundaryKind::OutwardFlux,[=](double,double){return -v;},0};
                print(solve_steady_heat_2d(p));
            } else {
                SteadyHeat3DProblem p;
                p.nx=p.ny=p.nz=1;p.width_m=p.height_m=p.depth_m=1;
                p.conductivity_W_m_K={1};p.source_W_m3={source};
                p.boundary[anchor]={HeatBoundaryKind::Temperature,[=](double,double,double){return temp;},0};
                p.boundary[pos]={HeatBoundaryKind::OutwardFlux,[=](double,double,double){return v;},0};
                p.boundary[neg]={HeatBoundaryKind::OutwardFlux,[=](double,double,double){return -v;},0};
                print(solve_steady_heat_3d(p));
            }
        } catch (const std::exception&) {std::cout<<"HOLD\n";}
    }
}
