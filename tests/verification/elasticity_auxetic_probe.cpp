#include "toxal/physics/linear_elasticity_3d.hpp"
#include <iomanip>
#include <iostream>
int main(){
    using namespace toxal::physics;
    std::cout<<std::setprecision(17);
    double E,nu,s;
    int mode;
    while(std::cin>>E>>nu>>s>>mode){
        LinearElasticity3DProblem problem;
        problem.mesh.nodes={{0.,0.,0.},{1.,0.,0.},{0.,1.,0.},{0.,0.,1.}};
        problem.mesh.elements={{0,1,2,3}};
        problem.cell_materials={{E,nu}};
        problem.recover_nodal_force_residual=true;
        if(mode==1||mode==2){
            problem.cell_thermal_expansion_per_kelvin={s};
            problem.cell_temperature_change_kelvin={1.};
        }
        for(std::size_t i=0;i<4;++i){
            const auto& p=problem.mesh.nodes[i];
            ElasticVector3D u{};
            if(mode==0||mode==2)u={s*p.x,s*p.y,s*p.z};
            if(mode==3)u={s*p.x,-s*p.y,0.};
            if(mode==4)u={2.*s*p.y,0.,0.};
            problem.prescribed_displacements.push_back({i,u});
        }
        try{
            const auto r=solve_linear_elasticity_3d(problem);
            if(!r.linear_solver.converged||r.nodal_force_residual_N.size()!=4){
                std::cout<<"HOLD,not converged\n";continue;
            }
            std::cout<<"PASS";
            for(double v:r.cell_stress.at(0))std::cout<<","<<v;
            std::cout<<","<<r.strain_energy_joules;
            for(const auto& f:r.nodal_force_residual_N)for(double v:f)std::cout<<","<<v;
            std::cout<<"\n";
        }catch(const std::exception&e){std::cout<<"HOLD,"<<e.what()<<"\n";}
    }
}
