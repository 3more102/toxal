#include "toxal/linalg/passive_graph_box.hpp"
#include <iostream>
#include <iomanip>
using namespace toxal::linalg;
int main(){
 std::cout<<std::setprecision(17);
 for(int kind=0;kind<3;++kind)for(int n:{3,5,8,16})for(double uncertainty:{0.,.015625,.125,1.})for(double scale:{1e-40,1.,1e40}){
  std::vector<GraphBoxInterval>s(n),q(n);std::vector<GraphBoxLink>e;
  for(int i=0;i<n;++i){
   auto si=(i==0||i==n-1||kind==2)?scale*(1+i%3):0;
   s[i]={si,si*(1+uncertainty)};
   auto qi=scale*((i*7+kind*3)%11-5)*.125;
   q[i]={qi-uncertainty*scale,qi+uncertainty*scale};
   if(i){auto g=scale*(1+(i*7)%5)*.25;e.push_back({(std::size_t)(kind==1?0:i-1),(std::size_t)i,{g,g*(1+uncertainty)}});}
   if(kind==2&&i>=2){auto g=scale*.5;e.push_back({(std::size_t)(i-2),(std::size_t)i,{g,g*(1+uncertainty)}});}
  }
  auto r=enclose_passive_graph_box(s,e,q);bool ok=r.status==GraphBoxStatus::Certified;
  if(ok&&verify_passive_graph_box(s,e,q,r.lower,r.upper).status!=GraphBoxStatus::Certified)return 1;
  std::cout<<"case,"<<kind<<','<<n<<','<<uncertainty<<','<<scale<<','<<static_cast<int>(r.status)<<','<<r.attempts<<','<<r.verification_work<<','<<r.factor_work<<'\n';
  for(int i=0;i<n;++i){std::cout<<"node,"<<i<<','<<s[i].low<<','<<s[i].high<<','<<q[i].low<<','<<q[i].high;if(ok)std::cout<<','<<r.lower[i]<<','<<r.upper[i];std::cout<<'\n';}
  for(auto a:e)std::cout<<"edge,"<<a.a<<','<<a.b<<','<<a.conductance.low<<','<<a.conductance.high<<'\n';
 }
}
