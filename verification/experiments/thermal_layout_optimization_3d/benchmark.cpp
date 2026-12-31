#include "suite.hpp"
#include "alloc_tracker.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <chrono>
#include <string>
using Clock=std::chrono::steady_clock;
template<class T>auto stream(const std::filesystem::path&p,T h){std::ofstream f(p);f<<h<<"\n"<<std::setprecision(17);return f;}
int main(int argc,char**argv){
 if(argc<2)return 2;const std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 auto summary=stream(dir/"summary.csv","id,n,mode,nodes,cells,groups,budget,initial_J,final_J,accepted,evaluations,residual,stop");
 auto nodes=stream(dir/"nodes.csv","id,node,x,y,z,w,u,lambda");
 auto cells=stream(dir/"cells.csv","id,cell,a,b,c,d,group,q,k,dk,dq");
 auto groups=stream(dir/"groups.csv","id,group,weight,fraction");
 auto trials=stream(dir/"trials.csv","id,trial,iteration,backtrack,step,J,volume,stepnorm,accepted");
 auto designs=stream(dir/"trial_designs.csv","id,trial,group,fraction");
 auto cost=stream(dir/"cost.csv","id,us,peak,largest,requests");
 std::size_t evals=0;
 for(auto cfg:{std::pair{3U,0U},std::pair{4U,1U},std::pair{4U,2U},std::pair{6U,2U}}){
  auto f=fixture(cfg.first,cfg.second);
  if(cfg.second==2)f.layout.max_iterations=80;
  const auto id=std::to_string(cfg.first)+"_"+std::to_string(cfg.second);
  alloc::start();auto start=Clock::now();
  const auto r=optimize_thermal_layout_3d(f.p,f.w,f.layout,solver_opts());
  const auto us=std::chrono::duration<double,std::micro>(Clock::now()-start).count();const auto a=alloc::stop();
  evals+=r.evaluations;
  summary<<id<<","<<cfg.first<<","<<cfg.second<<","<<f.p.mesh.nodes.size()<<","<<f.p.mesh.elements.size()<<","<<r.group_fractions.size()<<","<<f.layout.material_volume_fraction<<","<<r.trials.front().objective<<","<<r.sensitivity.objective<<","<<r.accepted_steps<<","<<r.evaluations<<","<<r.projected_residual<<","<<int(r.stop_reason)<<"\n";
  cost<<id<<","<<us<<","<<a.peak<<","<<a.largest<<","<<a.requests<<"\n";
  for(std::size_t i=0;i<f.p.mesh.nodes.size();++i){auto x=f.p.mesh.nodes[i];nodes<<id<<","<<i<<","<<x.x<<","<<x.y<<","<<x.z<<","<<f.w[i]<<","<<r.sensitivity.forward.values[i]<<","<<r.sensitivity.adjoint.solution[i]<<"\n";}
  for(std::size_t e=0;e<f.p.mesh.elements.size();++e){cells<<id<<","<<e;for(auto i:f.p.mesh.elements[e])cells<<","<<i;cells<<","<<(f.layout.cell_groups.empty()?e:f.layout.cell_groups[e])<<","<<f.p.cell_source[e]<<","<<std::lerp(f.layout.low_conductivity,f.layout.high_conductivity,r.cell_fractions[e])<<","<<r.sensitivity.d_objective_d_cell_diffusivity[e]<<","<<r.sensitivity.d_objective_d_cell_source[e]<<"\n";}
  for(std::size_t g=0;g<r.group_fractions.size();++g)groups<<id<<","<<g<<","<<r.group_volume_weights[g]<<","<<r.group_fractions[g]<<"\n";
  for(std::size_t t=0;t<r.trials.size();++t){const auto&z=r.trials[t];trials<<id<<","<<t<<","<<z.iteration<<","<<z.backtrack<<","<<z.step<<","<<z.objective<<","<<z.volume_fraction<<","<<z.projected_step_norm<<","<<z.accepted<<"\n";for(std::size_t g=0;g<z.group_fractions.size();++g)designs<<id<<","<<t<<","<<g<<","<<z.group_fractions[g]<<"\n";}
 }
 std::cout<<"4 native optimization cases, "<<evals<<" evaluated adjoint designs, "<<2*evals<<" solved linear systems\n";
}
