#include "toxal/linalg/affine_residual_envelope.hpp"
#include <random>
#include <array>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
using namespace toxal::linalg;
int main(int argc,char**argv){
 if(argc!=2)return 2;
 std::filesystem::path out=argv[1];std::filesystem::create_directories(out);
 std::ofstream lines(out/"lines.csv"),integrals(out/"envelope.csv"),hulls(out/"hull_steps.csv");
 for(auto* f:{&lines,&integrals,&hulls})*f<<std::setprecision(std::numeric_limits<long double>::max_digits10);
 lines<<"case,index,left,right\n";integrals<<"case,n,active,integral,trapezoid\n";hulls<<"case,step,intervals,active,envelope,trapezoid,accumulated\n";
 std::mt19937 rng(20270104);
 int lid=0;
 for(int n:{1,2,4,8,16,32})for(int v=0;v<20;++v,++lid){
  std::vector<AffineEndpointLine> f;
  for(int j=0;j<n;++j){
   const double a=double(int(rng()%2049)-1024)/32.,b=v%3==0?a:double(int(rng()%2049)-1024)/32.;
   f.push_back({a,b});
  }
  if(lid==0)f={{-1,1}};
  if(lid==1)f={{0,0}};
  if(lid==2)f={{-1e100L,1e100L}};
  const auto r=integrate_absolute_affine_envelope(f);
  if(r.status!=TimeResidualStatus::Available)return 5;
  for(std::size_t j=0;j<f.size();++j)lines<<lid<<','<<j<<','<<f[j].left<<','<<f[j].right<<'\n';
  integrals<<lid<<','<<f.size()<<','<<r.active_segments<<','<<r.integral<<','<<r.trapezoid<<'\n';
 }
 std::ofstream nodes(out/"nodes.csv"),edge(out/"edges.csv"),traj(out/"trajectory.csv"),audit(out/"audit.csv"),meta(out/"summary.csv");
 for(auto* f:{&nodes,&edge,&traj,&audit,&meta})*f<<std::setprecision(std::numeric_limits<long double>::max_digits10);
 nodes<<"case,step,node,capacity,source,baseline,activated,threshold,duration\n";
 edge<<"case,step,a,b,conductance\n";traj<<"case,endpoint,node,value\n";
 audit<<"case,step,intervals,supremum,rectangle,trapezoid,accumulated\n";meta<<"case,n,steps,status,row_work,estimate\n";
 int id=0;
 for(std::size_t n:{1,2,4})for(int count:{2,4,8,16})for(int variant=0;variant<6;++variant,++id){
  std::vector<double> c(n),initial(n);
  for(std::size_t i=0;i<n;++i){c[i]=1.+.5*double(i);initial[i]=variant%2==0?-1.+.25*double(i):2.-.25*double(i);}
  std::vector<NonlinearTimeStep> steps;std::vector<NonlinearImplicitStep> discrete;
  for(int k=0;k<count;++k){
   const double dt=2./count;
   NonlinearTimeStep s;s.duration=dt;s.source.resize(n);s.sinks.resize(n);
   NonlinearImplicitStep d;d.mass_rate.resize(n);
   for(std::size_t i=0;i<n;++i){
    s.source[i]=(variant%3==0?2.5:variant%3==1?-1.5:1.)+((k<count/2)?0:variant%2==0?-2.:2.)+.25*double(i);
    s.sinks[i]={.5+.25*double(i),variant<2?0.:1.5+.5*double(i),.25*double(i)};
    d.mass_rate[i]=c[i]/dt;
    nodes<<id<<','<<k<<','<<i<<','<<c[i]<<','<<s.source[i]<<','<<s.sinks[i].baseline<<','<<s.sinks[i].activated<<','<<s.sinks[i].threshold<<','<<dt<<'\n';
   }
   for(std::size_t i=0;i+1<n;++i){const double g=.5+.25*double(i);s.links.push_back({i,i+1,g});edge<<id<<','<<k<<','<<i<<','<<i+1<<','<<g<<'\n';}
   d.source=s.source;d.sinks=s.sinks;d.links=s.links;steps.push_back(s);discrete.push_back(d);
  }
  auto result=propagate_nonlinear_implicit_schedule(discrete,initial);
  if(result.status!=NonlinearScheduleStatus::Certified){std::cerr<<"discrete schedule withheld "<<id<<'\n';return 3;}
  std::vector<double> ep=initial;
  for(const auto& step:result.steps)ep.insert(ep.end(),step.representative.begin(),step.representative.end());
  const auto r=audit_nonlinear_graph_time_residual(c,steps,ep);
  if(r.status!=TimeResidualStatus::Available)return 4;
  const auto h=audit_nonlinear_graph_time_envelope(c,steps,ep);
  if(h.status!=TimeResidualStatus::Available)return 6;
  for(std::size_t k=0;k<h.steps.size();++k){const auto& v=h.steps[k];hulls<<id<<','<<k<<','<<v.affine_intervals<<','<<v.active_segments<<','<<v.envelope_estimate<<','<<v.trapezoid_estimate<<','<<v.accumulated_estimate<<'\n';}
  for(std::size_t k=0;k<=steps.size();++k)for(std::size_t i=0;i<n;++i)traj<<id<<','<<k<<','<<i<<','<<ep[k*n+i]<<'\n';
  for(std::size_t k=0;k<r.steps.size();++k){const auto& s=r.steps[k];audit<<id<<','<<k<<','<<s.intervals<<','<<s.supremum_rate<<','<<s.rectangle_estimate<<','<<s.trapezoid_estimate<<','<<s.accumulated_error_estimate<<'\n';}
  meta<<id<<','<<n<<','<<count<<','<<int(r.status)<<','<<r.row_work<<','<<r.final_error_estimate<<'\n';
 }
 // Manufactured scalar CN reconstruction, x'=-lambda*x, C=1.
 // This is an analytic discrete recurrence, independent of the T20 BE solver.
 std::ofstream cn(out/"cn.csv");cn<<std::setprecision(std::numeric_limits<long double>::max_digits10);
 cn<<"case,lambda,steps,step,left,right,estimate,trapezoid,accumulated\n";
 int cid=0;
 for(double lambda:{.25,1.,4.})for(int count:{2,4,8,16}){
  const double dt=2./count;
  NonlinearTimeStep step{dt,{0},{{lambda,0,0}},{}};
  std::vector<NonlinearTimeStep> ss(static_cast<std::size_t>(count),step);
  std::vector<double> endpoints{1.};
  for(int k=0;k<count;++k)endpoints.push_back(endpoints.back()*(1.-.5*dt*lambda)/(1.+.5*dt*lambda));
  const auto result=audit_nonlinear_graph_time_envelope(std::array<double,1>{1},ss,endpoints);
  if(result.status!=TimeResidualStatus::Available)return 7;
  for(std::size_t k=0;k<result.steps.size();++k){const auto& a=result.steps[k];cn<<cid<<','<<lambda<<','<<count<<','<<k<<','<<endpoints[k]<<','<<endpoints[k+1]<<','<<a.envelope_estimate<<','<<a.trapezoid_estimate<<','<<a.accumulated_estimate<<'\n';}
  ++cid;
 }
 std::cout<<"120 generic native hull cases, 72 native nonlinear schedule envelopes and 12 manufactured scalar CN cases\n";
}
