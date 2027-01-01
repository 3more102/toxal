#include "toxal/linalg/passive_graph_sensitivity.hpp"
#include <iostream>
#include <iomanip>
using namespace toxal::linalg;
int main(){
 std::cout<<std::setprecision(17);
 for(int kind=0;kind<4;++kind)for(int n:{8,16,32,64})for(int mode=0;mode<3;++mode)for(double scale:{1e-80,1.,1e80}){
  std::vector<double>s(n),q(n),c(n);std::vector<PassiveGraphLink>e;
  auto add=[&](int a,int b,int k){e.push_back({(std::size_t)a,(std::size_t)b,scale*(1+(k*7)%13)*.125});};
  for(int i=0;i<n;++i){s[i]=(i==0||i==n-1||i%11==0)?scale*(1+i%3):0;q[i]=scale*((i*13+kind*7)%19-9)*.125;
   c[i]=mode==0? q[i]/scale:mode==1? ((i*11+3)%17-8)*.25 : (i==n/2?1:0);
   if(i)add(kind==1?0:i-1,i,i);
   if(kind==2&&i>=3)add(i-3,i,i+4);
   if(kind==3&&i>=4){add(i-4,i,i+3);if(i%3==0)add(i-2,i,i+6);}
  }
  auto r=passive_graph_sensitivity(s,e,q,c);if(r.status!=GraphSensitivityStatus::Available)return 1;
  std::cout<<"case,"<<kind<<','<<n<<','<<mode<<','<<scale<<','<<r.functional<<','<<r.primal_relative_residual<<','<<r.adjoint_relative_residual<<','<<r.factor_work<<','<<r.total_work<<','<<r.factor_peak_edges<<'\n';
  for(int i=0;i<n;++i)std::cout<<"node,"<<i<<','<<s[i]<<','<<q[i]<<','<<c[i]<<','<<r.primal[i]<<','<<r.adjoint[i]<<','<<r.sink_derivative[i]<<','<<r.source_derivative[i]<<'\n';
  for(std::size_t j=0;j<e.size();++j){auto l=e[j];std::cout<<"edge,"<<l.a<<','<<l.b<<','<<l.conductance<<','<<r.edge_derivative[j]<<'\n';}
 }
}
