#include "toxal/linalg/passive_graph_relaxation.hpp"
#include <iostream>
#include <iomanip>
using namespace toxal::linalg;
int main(){
 std::cout<<std::setprecision(17);
 for(int kind=0;kind<4;++kind)for(int n:{2,4,8,16})for(double contrast:{1.,1e3,1e6})for(double scale:{1e-80,1.,1e80}){
  std::vector<double>c(n),s(n);std::vector<PassiveGraphLink>e;
  for(int i=0;i<n;++i){
   c[i]=scale*(1+i%3)*(i%2?contrast:1);
   s[i]=(i==0||i==n-1||(kind==3&&i==n/2))?scale*(1+i%5):0;
   if(i&&!(kind==3&&i==n/2))e.push_back({(std::size_t)(kind==1?0:i-1),(std::size_t)i,scale*(1+i%7)*.25});
   if(kind==2&&i>=2)e.push_back({(std::size_t)(i-2),(std::size_t)i,scale*.5});
  }
  auto r=enclose_graph_relaxation_rate(c,s,e);bool ok=r.status==GraphRelaxationStatus::Certified||r.status==GraphRelaxationStatus::WideCertified;
  std::cout<<"case,"<<kind<<','<<n<<','<<contrast<<','<<scale<<','<<static_cast<int>(r.status)<<','<<r.components<<','<<r.history.size()<<','<<r.work<<','<<r.factor_work;
  if(ok)std::cout<<','<<r.rate.lower<<','<<r.rate.upper<<','<<r.time_constant.lower<<','<<r.time_constant.upper;std::cout<<'\n';
  for(int i=0;i<n;++i)std::cout<<"node,"<<i<<','<<c[i]<<','<<s[i]<<'\n';
  for(auto a:e)std::cout<<"edge,"<<a.a<<','<<a.b<<','<<a.conductance<<'\n';
  for(std::size_t k=0;k<r.history.size();++k){auto&a=r.history[k];std::cout<<"witness,"<<k<<','<<a.rate.lower<<','<<a.rate.upper;
   for(auto v:a.positive_weights)std::cout<<','<<v;std::cout<<'\n';
   for(std::size_t j=0;j<a.components.size();++j)std::cout<<"component,"<<k<<','<<j<<','<<a.components[j].lower<<','<<a.components[j].upper<<'\n';
  }
 }
}
