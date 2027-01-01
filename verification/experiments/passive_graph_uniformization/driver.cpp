#include "toxal/linalg/passive_graph_uniformization.hpp"
#include <iomanip>
#include <iostream>
#include <vector>
using namespace toxal::linalg;
int main(){std::cout<<std::setprecision(17)<<"case,n,time,i,c,sink,x,result,bound,slices,terms,energy0,energy1\n";
 for(int id=0;id<48;++id){const int n=2+id%9;std::vector<double> c(n),s(n),x(n);std::vector<PassiveGraphLink> links;
 for(int i=0;i<n;++i){c[i]=.5+(i+id%3)*.25;s[i]=(id%2&&i%3==0)?1.:0.;x[i]=(id%3==0?-1.:0.)+double((i*7+id)%13)/4.;
 if(i>0)links.push_back({std::size_t(i-1),std::size_t(i),.25+(i%4)*.5});}
 if(id%4==0&&n>2)links.push_back({0,std::size_t(n-1),.125});
 double t=(id%6==0?100.:(id%6==1?.001:double(id%7+1)));
 PassiveGraphOptions o;o.truncation_relative_tolerance=1e-12;
 auto r=propagate_passive_graph(c,s,links,x,t,o);if(r.status!=PassiveGraphStatus::Converged)return 1;
 for(int i=0;i<n;++i)std::cout<<id<<","<<n<<","<<t<<","<<i<<","<<c[i]<<","<<s[i]<<","<<x[i]<<","<<r.field[i]<<","<<r.truncation_bound<<","<<r.slices<<","<<r.terms<<","<<r.weighted_energy_initial<<","<<r.weighted_energy_final<<"\n";
 }}
