#include "toxal/linalg/passive_graph_gradient_box.hpp"
#include <iostream>
#include <iomanip>
using namespace toxal::linalg;
int main(){
 std::cout<<std::setprecision(17);
 for(int kind=0;kind<3;++kind)for(int n:{2,3,5,8})for(double width:{0.,.125,1.})for(double scale:{0x1p-20,1.,0x1p20}){
  std::vector<GraphBoxInterval>s(n),q(n);std::vector<double>c(n);std::vector<GraphBoxLink>e;
  for(int i=0;i<n;++i){auto g=(i==0||i==n-1||kind==2)?scale*(1+i%3):0;
   s[i]={g,g*(1+width)};auto v=scale*((i*13+kind*7)%19-5)*.5;q[i]={v-width*scale*.25,v+width*scale*.25};c[i]=((i*11+kind*3)%13-6)*.25;
   if(i){auto b=scale*(1+i%7)*.25;e.push_back({(std::size_t)(kind==1?0:i-1),(std::size_t)i,{b,b*(1+width)}});}
   if(kind==2&&i>=2)e.push_back({(std::size_t)(i-2),(std::size_t)i,{scale*.5,scale*.5*(1+width)}});
  }
  auto r=enclose_passive_graph_gradient_box(s,e,q,c);bool ok=r.status==GradientBoxStatus::Certified;
  std::cout<<"case,"<<kind<<','<<n<<','<<width<<','<<scale<<','<<static_cast<int>(r.status)<<','<<r.primal_rescued<<','<<r.adjoint_rescued<<','<<r.primal_row_checks<<','<<r.adjoint_row_checks<<','<<r.verification_work;
  if(ok)std::cout<<','<<r.objective.low<<','<<r.objective.high;std::cout<<'\n';
  for(int i=0;i<n;++i){std::cout<<"node,"<<i<<','<<s[i].low<<','<<s[i].high<<','<<q[i].low<<','<<q[i].high<<','<<c[i];
   if(ok)std::cout<<','<<r.primal_lower[i]<<','<<r.primal_upper[i]<<','<<r.adjoint_lower[i]<<','<<r.adjoint_upper[i]<<','<<r.sink_derivative[i].low<<','<<r.sink_derivative[i].high<<','<<r.source_derivative[i].low<<','<<r.source_derivative[i].high;std::cout<<'\n';}
  for(std::size_t k=0;k<e.size();++k){auto a=e[k];std::cout<<"edge,"<<a.a<<','<<a.b<<','<<a.conductance.low<<','<<a.conductance.high;if(ok)std::cout<<','<<r.edge_derivative[k].low<<','<<r.edge_derivative[k].high;std::cout<<'\n';}
 }
}
