#include "toxal/linalg/driven_graph_uniformization.hpp"
#include <iomanip>
#include <iostream>
#include <vector>
using namespace toxal::linalg;
int main(){std::cout<<std::setprecision(17)<<"case,n,time,i,c,sink,x,power,result,temp_bound,sink_bound,slices,terms,energy0,energy1,injected,sink_energy,defect\n";
 for(int id=0;id<48;++id){const int n=2+id%9;std::vector<double> c(n),s(n),x(n),p(n);std::vector<PassiveGraphLink> links;
  for(int i=0;i<n;++i){c[i]=.5+(i+id%3)*.25;s[i]=(id%2&&i%3==0)?1.:0.;x[i]=(id%3==0?-1.:0.)+double((i*7+id)%13)/4.;p[i]=double((i*5+id)%11-5)/8.;
   if(i>0)links.push_back({std::size_t(i-1),std::size_t(i),.25+(i%4)*.5});}
  if(id%4==0&&n>2)links.push_back({0,std::size_t(n-1),.125});
  if(id%11==0)links.clear();
  double t=(id%6==0?100.:(id%6==1?.001:double(id%7+1)));
  PassiveGraphOptions o;o.truncation_relative_tolerance=1e-12;
  auto r=propagate_driven_passive_graph(c,s,links,x,p,t,o);if(r.status!=PassiveGraphStatus::Converged)return 1;
  for(int i=0;i<n;++i)std::cout<<id<<","<<n<<","<<t<<","<<i<<","<<c[i]<<","<<s[i]<<","<<x[i]<<","<<p[i]<<","<<r.field[i]<<","<<r.temperature_truncation_estimate<<","<<r.sink_energy_truncation_estimate<<","<<r.slices<<","<<r.terms<<","<<r.weighted_energy_initial<<","<<r.weighted_energy_final<<","<<r.injected_energy<<","<<r.sink_energy<<","<<r.balance_defect<<"\n";
 }}
