#include "toxal/linalg/passive_graph_interval_schedule.hpp"
#include <iostream>
#include <iomanip>
using namespace toxal::linalg;
int main(){
 std::cout<<std::setprecision(17);
 for(int kind=0;kind<3;++kind)for(int n:{2,3,5,8})for(double width:{0.,.125,1.})for(double scale:{0x1p-20,1.,0x1p20}){
  std::vector<double>il(n),ih(n);std::vector<IntervalImplicitGraphStep>steps;
  for(int i=0;i<n;++i){double x=((i*7+kind*3)%13-3)*.5;il[i]=x-width*.25;ih[i]=x+width*.25;}
  for(int k=0;k<4;++k){
   IntervalImplicitGraphStep a;a.mass_rate.resize(n);a.source.resize(n);a.sinks.resize(n);
   for(int i=0;i<n;++i){
    auto m=scale*(1+(i+k)%5)*.5,q=scale*((i*13+k*7)%17-8)*.25,s=scale*((i+k)%3)*.25,h=scale*(1+i%3)*.5,t=(1+(i+k)%5)*.5;
    a.mass_rate[i]={m,m*(1+width)};a.source[i]={q-width*scale*.25,q+width*scale*.25};a.sinks[i]={{s,s*(1+width)},{h,h*(1+width)},{t,t+width}};
    if(i){auto g=scale*(1+(i+k)%7)*.25;a.links.push_back({(std::size_t)(kind==1?0:i-1),(std::size_t)i,{g,g*(1+width)}});}
    if(kind==2&&i>=2)a.links.push_back({(std::size_t)(i-2),(std::size_t)i,{scale*.5,scale*.5*(1+width)}});
   }
   steps.push_back(std::move(a));
  }
  IntervalScheduleOptions o;o.maximum_sweeps_per_step=12;o.bisections_per_node=16;
  auto r=propagate_interval_implicit_schedule(steps,il,ih,o);
  std::cout<<"case,"<<kind<<','<<n<<','<<width<<','<<scale<<','<<static_cast<int>(r.status)<<','<<r.completed_steps<<','<<r.row_checks<<','<<r.verification_work<<','<<r.cuts<<','<<r.tightening_limited<<'\n';
  for(int i=0;i<n;++i)std::cout<<"initial,"<<i<<','<<il[i]<<','<<ih[i]<<'\n';
  for(std::size_t k=0;k<steps.size();++k){auto&a=steps[k];bool ok=r.status==IntervalScheduleStatus::Certified;
   if(ok){auto&l=r.steps[k];std::cout<<"step,"<<k<<','<<l.seed_lower<<','<<l.seed_upper<<','<<l.sweeps<<','<<l.seed_attempts<<'\n';}
   for(int i=0;i<n;++i){auto z=a.sinks[i];std::cout<<"node,"<<k<<','<<i<<','<<a.mass_rate[i].low<<','<<a.mass_rate[i].high<<','<<a.source[i].low<<','<<a.source[i].high<<','<<z.baseline.low<<','<<z.baseline.high<<','<<z.activated.low<<','<<z.activated.high<<','<<z.threshold.low<<','<<z.threshold.high;
    if(ok)std::cout<<','<<r.steps[k].lower[i]<<','<<r.steps[k].upper[i];std::cout<<'\n';}
   for(auto e:a.links)std::cout<<"edge,"<<k<<','<<e.a<<','<<e.b<<','<<e.conductance.low<<','<<e.conductance.high<<'\n';
   if(ok)for(auto c:r.steps[k].proof)std::cout<<"cut,"<<k<<','<<c.node<<','<<c.raise_lower<<','<<c.value<<'\n';
  }
 }
}
