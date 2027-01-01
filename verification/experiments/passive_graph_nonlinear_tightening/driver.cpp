#include "toxal/linalg/passive_graph_nonlinear_tightening.hpp"
#include <iostream>
#include <iomanip>
using namespace toxal::linalg;
int main(){
 std::cout<<std::setprecision(17);
 for(int kind=0;kind<3;++kind)for(int n:{2,5,8,16})for(double width:{0.,.125,1.})for(double scale:{0x1p-30,1.,0x1p30}){
  std::vector<ThresholdSinkBox>s(n);std::vector<GraphBoxInterval>q(n);std::vector<GraphBoxLink>e;
  for(int i=0;i<n;++i){auto g=(i==0||i==n-1||kind==2)?scale*(1+i%3):0;
   auto h=scale*(1+i%5)*.75,t=(1+i%4)*.5;
   s[i]={{g,g*(1+width)},{h,h*(1+width)},{t,t+width}};
   auto load=scale*((i*13+kind*7)%19-5)*.5;q[i]={load-width*scale*.25,load+width*scale*.25};
   if(i){auto b=scale*(1+i%7)*.25;e.push_back({(std::size_t)(kind==1?0:i-1),(std::size_t)i,{b,b*(1+width)}});}
   if(kind==2&&i>=2)e.push_back({(std::size_t)(i-2),(std::size_t)i,{scale*.5,scale*.5*(1+width)}});
  }
  auto r=tighten_nonlinear_graph_box(s,e,q);bool ok=r.status==NonlinearTighteningStatus::Certified;
  std::cout<<"case,"<<kind<<','<<n<<','<<width<<','<<scale<<','<<static_cast<int>(r.initial_status)<<','<<static_cast<int>(r.status)<<','<<r.rescued<<','<<r.proposal_sweeps<<','<<r.tightening_sweeps<<','<<r.row_checks<<','<<r.certificate_work<<','<<r.proof.size()<<'\n';
  for(int i=0;i<n;++i){auto a=s[i];std::cout<<"node,"<<i<<','<<a.baseline.low<<','<<a.baseline.high<<','<<a.activated.low<<','<<a.activated.high<<','<<a.threshold.low<<','<<a.threshold.high<<','<<q[i].low<<','<<q[i].high;
   if(ok)std::cout<<','<<r.initial_lower[i]<<','<<r.initial_upper[i]<<','<<r.lower[i]<<','<<r.upper[i];std::cout<<'\n';}
  for(auto a:e)std::cout<<"edge,"<<a.a<<','<<a.b<<','<<a.conductance.low<<','<<a.conductance.high<<'\n';
  for(auto c:r.proof)std::cout<<"cut,"<<c.node<<','<<c.raise_lower<<','<<c.value<<'\n';
 }
}
