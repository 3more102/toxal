#include "toxal/linalg/scheduled_driven_graph.hpp"
#include <iomanip>
#include <fstream>
#include <iostream>
#include <vector>
using namespace toxal::linalg;
int main(int argc,char**argv){if(argc!=2)return 2;std::ofstream led(argv[1]);led<<std::setprecision(17)<<"case,segment,duration,before,after,jump,final,injected,sink,temp_bound,sink_bound,slices,terms\n";std::cout<<std::setprecision(17)<<"case,n,i,initial,result,temp_bound,sink_bound,slices,terms,work,initial_energy,final_energy,injected,sink,jump,defect\n";
 for(int id=0;id<42;++id){const int n=2+id%7;std::vector<double> initial(n);std::vector<DrivenGraphSegment> a;
  for(int i=0;i<n;++i)initial[i]=double((i*7+id)%13-6)/4.;
  const int K=2+id%5;
  for(int k=0;k<K;++k){DrivenGraphSegment s;
   for(int i=0;i<n;++i){s.capacities.push_back(.5+((i+id+k*3)%9)*.25);s.sink.push_back((id+k)%2&&i%3==0?1.:0.);s.source_power.push_back(double((i*5+id+k*3)%11-5)/8.);
    if(i>0&&(id+k)%7!=0)s.links.push_back({std::size_t(i-1),std::size_t(i),.25+((i+k)%4)*.5});}
   if((id+k)%4==0&&n>2&&(id+k)%7!=0)s.links.push_back({0,std::size_t(n-1),.125});
   s.duration=(id+k)%8==0?0.:((id+k)%7==0?50.:.25*double((id+k)%6+1));a.push_back(s);
  }
  DrivenGraphScheduleOptions o;o.segment_solver.truncation_relative_tolerance=1e-12;
  auto r=propagate_driven_graph_schedule(a,initial,o);if(r.status!=DrivenGraphScheduleStatus::Converged)return 1;
  for(std::size_t k=0;k<r.ledger.size();++k){const auto& x=r.ledger[k];led<<id<<","<<k<<","<<x.duration<<","<<x.energy_before_jump<<","<<x.energy_after_jump<<","<<x.jump_defect<<","<<x.energy_final<<","<<x.injected<<","<<x.sink_integral<<","<<x.cumulative_temperature_truncation_estimate<<","<<x.cumulative_sink_truncation_estimate<<","<<x.slices<<","<<x.terms<<"\n";}
  for(int i=0;i<n;++i)std::cout<<id<<","<<n<<","<<i<<","<<initial[i]<<","<<r.field[i]<<","<<r.temperature_truncation_estimate<<","<<r.sink_energy_truncation_estimate<<","<<r.slices<<","<<r.terms<<","<<r.operator_work<<","<<r.initial_energy<<","<<r.final_energy<<","<<r.injected_energy<<","<<r.sink_energy<<","<<r.capacity_jump_defect<<","<<r.balance_defect<<"\n";
 }}
