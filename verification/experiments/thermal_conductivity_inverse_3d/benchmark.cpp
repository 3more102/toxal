#include "toxal/fem/thermal_conductivity_inverse_3d.hpp"
#include "alloc_tracker.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <chrono>
#include <cmath>
using namespace toxal;
template<class T>auto stream(const std::filesystem::path&p,T h){std::ofstream f(p);f<<h<<"\n"<<std::setprecision(17);return f;}
double exact(double x,double k0,double k1,double left,double right,double q){
 double g=(left-right-q*(.125/k0+.375/k1))/(.5/k0+.5/k1);
 double a=std::min(x,.5);return left-(g*a+q*a*a/2)/k0-(g*(x-a)+q*(x*x-a*a)/2)/k1;
}
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 auto summary=stream(dir/"summary.csv","id,n,mode,states,groups,cells,nodes,regularization,k0,k1,J,data,reg,stop,accepted,direct,sensitivity,projected,g0,g1");
 auto nodes=stream(dir/"nodes.csv","id,node,x,y,z");auto cells=stream(dir/"cells.csv","id,cell,a,b,c,d,group");
 auto obs=stream(dir/"observations.csv","id,state,node,value,weight,left,right,source");
 auto trials=stream(dir/"trials.csv","id,iteration,backtrack,step,k0,k1,J,data,reg,accepted");
 auto holdout=stream(dir/"holdout.csv","id,node,x,predicted,exact");
 auto fds=stream(dir/"fd.csv","id,k0,k1,parameter,step,adjoint,central");
 auto cost=stream(dir/"cost.csv","id,us,peak,requests");
 linalg::SolverOptions solver{4000,1e-12,1e-13,linalg::PreconditionerType::IncompleteCholesky0};
 for(auto cfg:{std::pair{4U,0U},std::pair{8U,0U},std::pair{12U,0U},std::pair{8U,1U},std::pair{8U,2U},std::pair{8U,3U}}){
  const auto n=cfg.first,mode=cfg.second;auto id=std::to_string(n)+"_"+std::to_string(mode);
  auto mesh=fem::make_box_mesh_3d(0,1,0,.5,0,.5,n,n/2,n/2).mesh;
  fem::ThermalConductivityInverseOptions3D o;o.lower={.8,.8};o.upper={8,8};o.prior={3,3};o.initial={3,3};
  o.max_iterations=150;o.projected_tolerance=1e-6;
  if(mode==1)o.initial={1.5,4.5}; // exact ratio, wrong absolute scale, one source-free state
  if(mode==3)o.regularization=.01;
  auto true0=2.,true1=6.;
  for(std::size_t i=0;i<mesh.nodes.size();++i){auto x=mesh.nodes[i];nodes<<id<<","<<i<<","<<x.x<<","<<x.y<<","<<x.z<<"\n";}
  for(std::size_t c=0;c<mesh.elements.size();++c){auto t=mesh.elements[c];double x=0;for(auto j:t)x+=mesh.nodes[j].x/4.;auto group=x<.5?0:1;o.cell_groups.push_back(group);cells<<id<<","<<c;for(auto j:t)cells<<","<<j;cells<<","<<group<<"\n";}
  const auto state_model=[&](double left,double right,double source){
   fem::ScalarDiffusion3DProblem m;m.mesh=mesh;m.cell_source.assign(mesh.elements.size(),source);
   for(std::size_t i=0;i<mesh.nodes.size();++i){auto x=mesh.nodes[i].x;if(x==0||x==1)m.dirichlet_constraints.push_back({i,x==0?left:right});}
   return m;
  };
  std::vector<fem::ThermalInverseExperiment3D> states;
  for(unsigned s=0;s<(mode==1?1:2);++s){
   double right=s==0?310.:300.,q=s==0?0.:20.;
   fem::ThermalInverseExperiment3D e;e.model=state_model(300,right,q);
   for(std::size_t i=0;i<mesh.nodes.size();++i){auto x=mesh.nodes[i];
    if(x.y==.25&&x.z==.25&&x.x>0&&x.x<1){
     auto v=exact(x.x,true0,true1,300,right,q);
     // Deterministic declared synthetic perturbation, not measured noise.
     if(mode>=2)v+=.025*std::sin(11*x.x+double(s));
     e.observations.push_back({i,v,1.});
     obs<<id<<","<<s<<","<<i<<","<<v<<",1,300,"<<right<<","<<q<<"\n";
    }
   }
   states.push_back(std::move(e));
  }
  alloc::start();auto begin=std::chrono::steady_clock::now();
  auto r=fem::fit_thermal_conductivity_3d(states,o,solver);
  auto us=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-begin).count();auto a=alloc::stop();
  auto k=r.group_conductivity;
  summary<<id<<","<<n<<","<<mode<<","<<states.size()<<",2,"<<mesh.elements.size()<<","<<mesh.nodes.size()<<","<<o.regularization<<","<<k[0]<<","<<k[1]<<","<<r.evaluation.objective<<","<<r.evaluation.data_misfit<<","<<r.evaluation.regularization<<","<<int(r.stop_reason)<<","<<r.accepted_steps<<","<<r.direct_solves<<","<<r.sensitivity_calls<<","<<r.projected_residual<<","<<r.evaluation.gradient[0]<<","<<r.evaluation.gradient[1]<<"\n";
  cost<<id<<","<<us<<","<<a.peak<<","<<a.requests<<"\n";
  for(auto& t:r.trials)trials<<id<<","<<t.iteration<<","<<t.backtrack<<","<<t.step<<","<<t.conductivity[0]<<","<<t.conductivity[1]<<","<<t.objective<<","<<t.data_misfit<<","<<t.regularization<<","<<t.accepted<<"\n";
  auto h=state_model(305,315,10);for(auto g:o.cell_groups)h.cell_diffusivity.push_back(k[g]);
  auto hold=fem::solve_scalar_diffusion_3d(h,solver);
  if(!hold.linear_solver.converged)throw std::runtime_error("holdout not converged");
  for(std::size_t i=0;i<mesh.nodes.size();++i){auto x=mesh.nodes[i];
   if(x.y==.25&&x.z==.25)holdout<<id<<","<<i<<","<<x.x<<","<<hold.values[i]<<","<<exact(x.x,true0,true1,305,315,10)<<"\n";}
  // Native central gradients with independent perturbation sizes at the prior.
  std::vector<double> fdpoint{3.,4.};
  auto g=fem::evaluate_thermal_conductivity_observations_3d(states,fdpoint,o,solver);
  for(std::size_t j=0;j<2;++j){auto plus=fdpoint,minus=fdpoint;double d=1e-4;plus[j]+=d;minus[j]-=d;
   auto ep=fem::evaluate_thermal_conductivity_observations_3d(states,plus,o,solver);
   auto em=fem::evaluate_thermal_conductivity_observations_3d(states,minus,o,solver);
   fds<<id<<","<<fdpoint[0]<<","<<fdpoint[1]<<","<<j<<","<<d<<","<<g.gradient[j]<<","<<(ep.objective-em.objective)/(2*d)<<"\n";
  }
 }
 std::cout<<"6 inverse fits +6 native holdout solves +30 sensitivity evaluations for finite-difference probes\n";
}
