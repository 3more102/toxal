#include "toxal/linalg/passive_graph_nonlinear.hpp"
#include <iostream>
#include <iomanip>
using namespace toxal::linalg;
int main(){
 std::cout<<std::setprecision(17);
 for(int kind=0;kind<3;++kind)for(int n:{3,5,8,16})for(double gain:{0.,1.,16.,128.})for(double scale:{0x1p-30,1.,0x1p30}){
  std::vector<ThresholdSink>s(n);std::vector<double>q(n);std::vector<PassiveGraphLink>e;
  for(int i=0;i<n;++i){
   s[i]={(i==0||i==n-1||kind==2)?scale*(1+i%3):0,scale*gain*(1+i%5)*.25,(1+i%4)*.5};
   q[i]=scale*((i*13+kind*7)%19-5)*.5;
   if(i)e.push_back({(std::size_t)(kind==1?0:i-1),(std::size_t)i,scale*(1+i%7)*.25});
   if(kind==2&&i>=2)e.push_back({(std::size_t)(i-2),(std::size_t)i,scale*.5});
  }
  auto r=solve_nonlinear_passive_graph(s,e,q);bool ok=r.status==NonlinearGraphStatus::Certified||r.status==NonlinearGraphStatus::WideCertified;
  if(ok&&verify_nonlinear_passive_graph(s,e,q,r.lower,r.upper).status!=NonlinearGraphStatus::Certified)return 1;
  std::cout<<"case,"<<kind<<','<<n<<','<<gain<<','<<scale<<','<<static_cast<int>(r.status)<<','<<r.iterations<<','<<r.certificate_attempts<<','<<r.factor_work<<','<<r.verification_work<<','<<r.activated_nodes<<','<<r.observed_maximum_residual<<','<<r.relative_width<<'\n';
  for(int i=0;i<n;++i){std::cout<<"node,"<<i<<','<<s[i].baseline<<','<<s[i].activated<<','<<s[i].threshold<<','<<q[i];if(ok)std::cout<<','<<r.lower[i]<<','<<r.upper[i]<<','<<r.field[i];std::cout<<'\n';}
  for(auto a:e)std::cout<<"edge,"<<a.a<<','<<a.b<<','<<a.conductance<<'\n';
 }
}
