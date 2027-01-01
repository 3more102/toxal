#include "toxal/linalg/passive_graph_identification.hpp"
#include <iostream>
#include <iomanip>
#include <cmath>
using namespace toxal::linalg;
int main(){
 std::cout<<std::setprecision(17);
 for(int kind=0;kind<3;++kind)for(int n:{3,5,8,16})for(int mode=0;mode<4;++mode)for(double scale:{0x1p-40,1.,0x1p40}){
  std::vector<IdentificationEdge>e;std::vector<std::size_t>sinks;std::vector<double>g,s;
  for(int i=0;i<n;++i){
   if(i){e.push_back({(std::size_t)(kind==1?0:i-1),(std::size_t)i});g.push_back((1+i%7)*.25);}
   if(kind==2&&i>=2){e.push_back({(std::size_t)(i-2),(std::size_t)i});g.push_back((1+i%3)*.5);}
   if(i==0||i%2==0){sinks.push_back(i);s.push_back((1+i%5)*.5);}
  }
  std::vector<GraphSteadyObservation>o;
  for(int k=0;k<5;++k){
   GraphSteadyObservation u;u.field.resize(n);u.source.resize(n);
   for(int i=0;i<n;++i)u.field[i]=scale*(1+((i*13+(mode==1?0:k)*17+i*k*(mode==1?0:7))%23))*.25;
   for(std::size_t j=0;j<e.size();++j){auto l=e[j];auto v=g[j]*(u.field[l.a]-u.field[l.b]);u.source[l.a]+=v;u.source[l.b]-=v;}
   for(std::size_t j=0;j<sinks.size();++j)u.source[sinks[j]]+=s[j]*u.field[sinks[j]];
   if(mode==2&&k==4)u.source[0]+=scale*.25; // inconsistent repeated observation set
   if(mode==3)for(auto&v:u.source)v=-v; // active fitted coefficients
   o.push_back(std::move(u));
  }
  auto r=identify_passive_graph(n,e,sinks,o);
  std::cout<<"case,"<<kind<<','<<n<<','<<mode<<','<<scale<<','<<static_cast<int>(r.status)<<','<<r.modular_rank<<','<<r.numerical_rank<<','<<r.rank_witness_prime<<','<<r.scaled_triangular_condition<<','<<r.relative_residual<<','<<r.work<<'\n';
  for(std::size_t j=0;j<e.size();++j){std::cout<<"edge,"<<e[j].a<<','<<e[j].b<<','<<g[j];if(r.status==GraphIdentificationStatus::Available)std::cout<<','<<r.edge_conductance[j];std::cout<<'\n';}
  for(std::size_t j=0;j<sinks.size();++j){std::cout<<"sink,"<<sinks[j]<<','<<s[j];if(r.status==GraphIdentificationStatus::Available)std::cout<<','<<r.sink_conductance[j];std::cout<<'\n';}
  for(std::size_t k=0;k<o.size();++k)for(int i=0;i<n;++i)std::cout<<"obs,"<<k<<','<<i<<','<<o[k].field[i]<<','<<o[k].source[i]<<'\n';
 }
}
