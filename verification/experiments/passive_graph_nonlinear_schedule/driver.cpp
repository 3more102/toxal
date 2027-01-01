#include "toxal/linalg/passive_graph_nonlinear_schedule.hpp"
#include <iostream>
#include <iomanip>
using namespace toxal::linalg;
int main(){
 std::cout<<std::setprecision(17);
 for(int kind=0;kind<3;++kind)for(int n:{2,3,5,8})for(int mode=0;mode<3;++mode)for(double scale:{0x1p-20,1.,0x1p20}){
  std::vector<double>initial(n);std::vector<NonlinearImplicitStep>steps;
  for(int i=0;i<n;++i)initial[i]=((i*7+kind*3)%13-3)*.5;
  for(int k=0;k<6;++k){
   NonlinearImplicitStep a;a.mass_rate.resize(n);a.source.resize(n);a.sinks.resize(n);
   for(int i=0;i<n;++i){
    a.mass_rate[i]=scale*(1+(i+k)%5)*.5;
    a.source[i]=mode==0?0:scale*((i*13+k*7)%17-8)*.25;
    a.sinks[i]={scale*((i+k)%3)*.25,scale*(mode==2?32.:2.)*(1+i%3)*.25,(1+(i+k)%5)*.5};
    if(i)a.links.push_back({(std::size_t)(kind==1?0:i-1),(std::size_t)i,scale*(1+(i+k)%7)*.25});
    if(kind==2&&i>=2)a.links.push_back({(std::size_t)(i-2),(std::size_t)i,scale*.5});
   }
   steps.push_back(std::move(a));
  }
  auto r=propagate_nonlinear_implicit_schedule(steps,initial);
  std::cout<<"case,"<<kind<<','<<n<<','<<mode<<','<<scale<<','<<static_cast<int>(r.status)<<','<<r.completed_steps<<','<<r.factor_work<<','<<r.inner_verification_work<<','<<r.outer_verification_work<<'\n';
  for(int i=0;i<n;++i)std::cout<<"initial,"<<i<<','<<initial[i]<<'\n';
  for(std::size_t k=0;k<steps.size();++k){auto&a=steps[k];
   if(r.status==NonlinearScheduleStatus::Certified){auto&l=r.steps[k];std::cout<<"step,"<<k<<','<<l.quadratic_before<<','<<l.quadratic_after<<','<<l.increment_dissipation<<','<<l.sink_edge_dissipation<<','<<l.source_work<<','<<l.balance_defect<<','<<l.maximum_width<<','<<l.attempts<<'\n';}
   for(int i=0;i<n;++i){auto z=a.sinks[i];std::cout<<"node,"<<k<<','<<i<<','<<a.mass_rate[i]<<','<<a.source[i]<<','<<z.baseline<<','<<z.activated<<','<<z.threshold;
    if(r.status==NonlinearScheduleStatus::Certified){auto&l=r.steps[k];std::cout<<','<<l.lower[i]<<','<<l.upper[i]<<','<<l.representative[i];}std::cout<<'\n';}
   for(auto e:a.links)std::cout<<"edge,"<<k<<','<<e.a<<','<<e.b<<','<<e.conductance<<'\n';
  }
 }
}
