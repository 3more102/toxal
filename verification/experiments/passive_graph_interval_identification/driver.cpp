#include "toxal/linalg/passive_graph_interval_identification.hpp"
#include <iostream>
#include <iomanip>
using namespace toxal::linalg;
int main(){
 std::cout<<std::setprecision(17);
 for(int n:{3,5,8})for(int topology=0;topology<2;++topology)for(int mode=0;mode<4;++mode)for(double scale:{0x1p-30,1.,0x1p30}){
  std::vector<IdentificationEdge>e;std::vector<std::size_t>sinks;std::vector<double>g,s;
  for(int i=0;i<n;++i){
   if(i){e.push_back({(std::size_t)(topology?0:i-1),(std::size_t)i});g.push_back((1+i%5)*.25);}
   if(i==0||i%2==0){sinks.push_back(i);s.push_back((1+i%3)*.5);}
  }
  std::vector<GraphBoxInterval>prior(e.size()+sinks.size(),{0,4});
  std::vector<GraphBoundedObservation>o;
  for(int k=0;k<4;++k){
   GraphBoundedObservation u;u.field.resize(n);u.source.resize(n);std::vector<double>q(n);
   for(int i=0;i<n;++i)u.field[i]=scale*(1+((i*13+(mode==1?0:k)*17+i*k*(mode==1?0:7))%23))*.25;
   for(std::size_t j=0;j<e.size();++j){auto l=e[j];auto v=g[j]*(u.field[l.a]-u.field[l.b]);q[l.a]+=v;q[l.b]-=v;}
   for(std::size_t j=0;j<sinks.size();++j)q[sinks[j]]+=s[j]*u.field[sinks[j]];
   // Repeated first field, disjoint load interval for one row (known infeasible).
   if(mode==2&&k==3){u=o.front();u.source[0].low+=10*scale;u.source[0].high+=10*scale;o.push_back(std::move(u));continue;}
   for(int i=0;i<n;++i)u.source[i]={q[i]-scale*.03125,q[i]+scale*.03125};
   o.push_back(std::move(u));
  }
  IntervalIdentificationOptions opt;opt.maximum_sweeps=4;opt.bisections_per_side=12;
  if(mode==3)opt.maximum_row_checks=16;
  auto r=contract_passive_graph_parameters(n,e,sinks,o,prior,opt);
  std::cout<<"case,"<<n<<','<<topology<<','<<mode<<','<<scale<<','<<static_cast<int>(r.status)<<','<<r.row_checks<<','<<r.sweeps<<','<<r.infeasible_row<<','<<r.proof.size()<<','<<r.feasible_midpoint.size()<<'\n';
  for(std::size_t j=0;j<e.size();++j)std::cout<<"edge,"<<e[j].a<<','<<e[j].b<<','<<g[j]<<'\n';
  for(std::size_t j=0;j<sinks.size();++j)std::cout<<"sink,"<<sinks[j]<<','<<s[j]<<'\n';
  for(std::size_t k=0;k<o.size();++k)for(int i=0;i<n;++i)std::cout<<"obs,"<<k<<','<<i<<','<<o[k].field[i]<<','<<o[k].source[i].low<<','<<o[k].source[i].high<<'\n';
  for(std::size_t j=0;j<prior.size();++j){std::cout<<"prior,"<<j<<','<<prior[j].low<<','<<prior[j].high;
   if(!r.parameters.empty())std::cout<<','<<r.parameters[j].low<<','<<r.parameters[j].high;
   if(!r.feasible_midpoint.empty())std::cout<<','<<r.feasible_midpoint[j];std::cout<<'\n';}
  for(auto c:r.proof)std::cout<<"cut,"<<c.row<<','<<c.parameter<<','<<c.raise_lower<<','<<c.value<<'\n';
 }
}
