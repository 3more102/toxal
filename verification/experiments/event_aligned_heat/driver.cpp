#include "toxal/fvm/event_aligned_heat_3d.hpp"
#include <iostream>
#include <iomanip>
#include <filesystem>
#include <fstream>
#include <stdexcept>
using namespace toxal::fvm;
const toxal::linalg::SolverOptions opts{3000,1e-12,1e-15,toxal::linalg::PreconditionerType::IncompleteCholesky0};
void require(bool b,const char* s){if(!b)throw std::runtime_error(s);}
TransientHeat3DProblem fixture(int n,int variant,int nominal_steps,int method){
    TransientHeat3DProblem p;p.spatial.nx=n;p.spatial.ny=p.spatial.nz=1;
    p.spatial.width_m=p.spatial.height_m=p.spatial.depth_m=1;
    p.spatial.conductivity_W_m_K.assign(n,1.);
    for(int i=0;i<n;++i){p.volumetric_capacity_J_m3_K.push_back(2.+i);p.initial_temperature_K.push_back(300.+i*.4);p.spatial.source_W_m3.push_back(1.+i*3.);}
    p.dt_s=1./nominal_steps;p.steps=nominal_steps;p.scheme=method?HeatTimeScheme::CrankNicolson:HeatTimeScheme::BackwardEuler;
    if(variant==1)p.source_schedule={{0.,2.},{.5,0.}};
    if(variant==2)p.source_schedule={{0.,0.},{.5,2.}};
    if(variant>=3){
        p.source_schedule={{0.,2.},{.31,0.},{.73,1.}};
        p.spatial.boundary[0]={HeatBoundaryKind::OutwardFlux,[](double,double,double){return -3.;}};
        p.outward_flux_schedule={{0.,1.},{.19,3.},{.68,0.}};
        if(variant>=4){
            p.spatial.boundary[1]={HeatBoundaryKind::OutwardFlux,[](double,double,double){return 1.;}};
            p.face_outward_flux_schedule[1]={{0.,0.},{.23,2.},{.91,1.}};
        }
        if(variant==5)p.spatial.boundary[5]={HeatBoundaryKind::Convection,[](double,double,double){return 290.;},2.};
    }
    return p;
}
int main(int argc,char**argv){
 if(argc!=2)return 2;
 std::filesystem::create_directories(argv[1]);
 std::ofstream summary(std::string(argv[1])+"/summary.csv"),field(std::string(argv[1])+"/field.csv"),trace(std::string(argv[1])+"/trace.csv");
 summary<<"case,n,variant,nominal_steps,method,accepted,setup,global_defect,local_defect\n";
 field<<"case,cell,event_value,average_value\n";
 trace<<"case,step,start,end,dt,source_scale,shared_flux_scale,right_override,source_J,outward_J,stored_J,defect_J,local_defect_J\n";
 summary<<std::setprecision(17);field<<std::setprecision(17);trace<<std::setprecision(17);
 unsigned cases=0;
 for(int n:{1,2,6})for(int v=0;v<6;++v)for(int k:{1,2,8,32})for(int m=0;m<2;++m){
  auto p=fixture(n,v,k,m);auto r=solve_event_aligned_heat_3d({p,1000},opts);auto avg=solve_transient_heat_3d(p,opts);
  if(r.state!=EventAlignedHeatStop3D::Complete)std::cerr<<"Failed n,v,k,m "<<n<<","<<v<<","<<k<<","<<m<<" state "<<int(r.state)<<" at "<<r.time_s<<"\n";
  require(r.state==EventAlignedHeatStop3D::Complete&&r.time_s==p.dt_s*p.steps,"complete event schedule");
  require(avg.state==HeatRunState::Complete,"native avg complete");
  double t=0,e=0,local=0;
  for(size_t j=0;j<r.accepted.size();++j){
   auto&a=r.accepted[j];require(a.start_s==t&&a.end_s>a.start_s&&a.duration_s==a.end_s-a.start_s&&a.duration_s<=p.dt_s&&a.energy.time_s==a.end_s,"event clock");
   for(auto*s:{&p.source_schedule,&p.outward_flux_schedule,&p.face_outward_flux_schedule[1]})
    for(auto b:*s) require(!(a.start_s<b.start_s&&b.start_s<a.end_s),"event not crossed");
   trace<<cases<<","<<j+1<<","<<a.start_s<<","<<a.end_s<<","<<a.duration_s<<","<<a.source_scale<<","<<a.shared_flux_scale<<","<<a.face_flux_scales[1].value_or(-1)<<","<<a.energy.source_J<<","<<a.energy.outward_J<<","<<a.energy.stored_J<<","<<a.energy.signed_balance_defect_J<<","<<a.energy.max_cell_balance_defect_J<<"\n";
   t=a.end_s;e+=a.energy.signed_balance_defect_J;local=std::max(local,a.energy.max_cell_balance_defect_J);
  }
  summary<<cases<<","<<n<<","<<v<<","<<k<<","<<m<<","<<r.accepted.size()<<","<<r.factor_builds<<","<<e<<","<<local<<"\n";
  for(int i=0;i<n;++i)field<<cases<<","<<i<<","<<r.temperature_K[i]<<","<<avg.temperature_K[i]<<"\n";
  ++cases;
 }
 auto p=fixture(2,5,2,1);auto budget=solve_event_aligned_heat_3d({p,1},opts);
 require(budget.state==EventAlignedHeatStop3D::StepBudget&&budget.accepted.size()==1&&budget.time_s==budget.accepted.back().end_s,"bounded accepted prefix");
 p.energy_limit_J=1e-30;auto rejected=solve_event_aligned_heat_3d({p,100},opts);
 require(rejected.state==EventAlignedHeatStop3D::NativeRejection&&rejected.native_state==HeatRunState::EnergyLimit&&rejected.rejected_energy&&rejected.time_s==0&&rejected.temperature_K==p.initial_temperature_K,"transactional energy rejection");
 auto bad=fixture(2,0,1,0);bad.source_schedule={{0.,1.},{.5,1.},{.5,2.}};bool caught=false;try{(void)solve_event_aligned_heat_3d({bad,10},opts);}catch(const std::invalid_argument&){caught=true;}require(caught,"invalid duplicate event");
 bad=fixture(2,0,1,0);bad.spatial.boundary[1]={HeatBoundaryKind::Convection,[](double,double,double){return 290.;},2.};bad.face_outward_flux_schedule[1]={{0.,1.}};caught=false;try{(void)solve_event_aligned_heat_3d({bad,10},opts);}catch(const std::invalid_argument&){caught=true;}require(caught,"invalid nonflux override");
 std::cout<<cases<<" native event-aligned and average-load cases; budget, rejected trial, duplicate event, invalid wall override controls pass\n";
}
