#include "toxal/fvm/transient_heat_3d.hpp"
#include <iostream>
#include <iomanip>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <stdexcept>
using namespace toxal::fvm;
const toxal::linalg::SolverOptions opts{3000,1e-12,1e-15,toxal::linalg::PreconditionerType::IncompleteCholesky0};
void require(bool good,const char* msg){if(!good)throw std::runtime_error(msg);}
TransientHeat3DProblem fixture(int n,int variant,int steps,int method) {
    TransientHeat3DProblem p; p.spatial.nx=n; p.spatial.ny=p.spatial.nz=1;
    p.spatial.width_m=p.spatial.height_m=p.spatial.depth_m=1;
    p.spatial.conductivity_W_m_K.assign(n,1.);
    for(int i=0;i<n;++i){
        p.volumetric_capacity_J_m3_K.push_back(2.+i);
        p.initial_temperature_K.push_back(300.+i*.4);
        p.spatial.source_W_m3.push_back(1.+i*2.);
    }
    p.steps=steps;p.dt_s=1./steps;
    p.scheme=method?HeatTimeScheme::CrankNicolson:HeatTimeScheme::BackwardEuler;
    if(variant==1)p.source_schedule={{0.,2.},{.31,0.},{.73,1.}};
    if(variant==2)p.source_schedule={{0.,0.},{.31,2.},{.73,0.}};
    if(variant==3){
        p.spatial.boundary[0]={HeatBoundaryKind::OutwardFlux,[](double,double,double){return -3.;}};
        p.face_outward_flux_schedule[0]={{0.,1.},{.19,3.},{.68,0.}};
        p.source_schedule={{0.,2.},{.31,0.},{.73,1.}};
    }
    if(variant==4){
        p.spatial.boundary[1]={HeatBoundaryKind::Convection,[](double,double,double){return 290.;},2.};
        p.source_schedule={{0.,2.},{.31,0.},{.73,1.}};
    }
    return p;
}
int main(int argc,char**argv){
    if(argc!=2)return 2;
    std::filesystem::create_directories(argv[1]); std::ofstream summary(std::string(argv[1])+"/summary.csv"),field(std::string(argv[1])+"/field.csv"),audit(std::string(argv[1])+"/audit.csv");
    summary<<"case,n,variant,steps,method,bound,max_cell_energy_defect\n"; field<<"case,cell,value\n";audit<<"case,step,time,interval_bound,cumulative_bound,subintervals\n";
    summary<<std::setprecision(17);field<<std::setprecision(17);audit<<std::setprecision(17);
    unsigned cases=0;
    for(int n:{1,2,5})for(int v=0;v<5;++v)for(int steps:{1,2,8,32})for(int method=0;method<2;++method){
        auto p=fixture(n,v,steps,method);
        auto ordinary=solve_transient_heat_3d(p,opts);auto r=audit_transient_heat_3d(p,opts);
        require(ordinary.state==HeatRunState::Complete,"ordinary state");
        require(r.integration.state==ordinary.state&&r.integration.temperature_K==ordinary.temperature_K,"native field equality");
        require(r.integration.accepted.size()==ordinary.accepted.size()&&r.residual.size()==ordinary.accepted.size(),"accepted size");
        require(r.integration.factor_builds==ordinary.factor_builds&&r.integration.multigrid_hierarchy_builds==ordinary.multigrid_hierarchy_builds,"factor accounting unchanged");
        double ed=0;
        for(size_t k=0;k<ordinary.accepted.size();++k){
            const auto&a=ordinary.accepted[k];const auto&b=r.integration.accepted[k];const auto&c=r.residual[k];
            require(a.time_s==b.time_s&&a.source_J==b.source_J&&a.outward_J==b.outward_J&&a.stored_J==b.stored_J&&a.signed_balance_defect_J==b.signed_balance_defect_J&&a.max_cell_balance_defect_J==b.max_cell_balance_defect_J&&a.linear_iterations==b.linear_iterations,"native ledger equality");
            require(c.time_s==a.time_s&&std::isfinite(c.cumulative_residual_bound_K_sqrt_J_per_K)&&c.interval_residual_bound_K_sqrt_J_per_K>=0,"audit validity");
            audit<<cases<<","<<k+1<<","<<c.time_s<<","<<c.interval_residual_bound_K_sqrt_J_per_K<<","<<c.cumulative_residual_bound_K_sqrt_J_per_K<<","<<c.load_subintervals<<"\n";
            ed=std::max(ed,a.max_cell_balance_defect_J);
        }
        summary<<cases<<","<<n<<","<<v<<","<<steps<<","<<method<<","<<r.residual.back().cumulative_residual_bound_K_sqrt_J_per_K<<","<<ed<<"\n";
        for(int i=0;i<n;++i)field<<cases<<","<<i<<","<<r.integration.temperature_K[i]<<"\n";
        ++cases;
    }
    // Explicit rejection check: accepted audit must never include failed trial.
    auto p=fixture(2,4,4,1);p.energy_limit_J=1e-30;
    auto r=audit_transient_heat_3d(p,opts);
    require(r.integration.state==HeatRunState::EnergyLimit,"expected energy rejection");
    require(r.residual.size()==r.integration.accepted.size(),"audit does not publish rejected trial");
    std::cout<<cases<<" native cases; ordinary and audited fields, full energy ledger and factor stats identical. Energy gate rejected trial without adding audit row.\n";
}
