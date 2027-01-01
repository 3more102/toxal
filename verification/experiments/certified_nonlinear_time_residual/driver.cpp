#include "toxal/linalg/certified_nonlinear_time_residual.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
using namespace toxal::linalg;
int main(int argc,char**argv){
 if(argc!=2)return 2;
 std::filesystem::path out=argv[1];std::filesystem::create_directories(out);
 std::ofstream cert(out/"certificates.csv"),ledger(out/"certified_steps.csv");
 cert<<std::setprecision(std::numeric_limits<double>::max_digits10);ledger<<std::setprecision(std::numeric_limits<double>::max_digits10);
 cert<<"case,budget,status,final_upper,rate_rows\n";
 ledger<<"case,budget,step,integral_upper,accumulated_upper,affine_leaves,ambiguous_leaves,inner_limited_leaves\n";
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
  for(std::size_t cap:{1,4,16,128}){
   CertifiedTimeResidualOptions options;options.maximum_outer_leaves=cap;options.affine_options.maximum_leaves=64;
   const auto q=certify_nonlinear_graph_time_residual(c,steps,ep,0,options);
   cert<<id<<','<<cap<<','<<int(q.status)<<','<<q.final_error_upper<<','<<q.rate_rows<<'\n';
   if(q.status!=CertifiedTimeStatus::Certified&&q.status!=CertifiedTimeStatus::BudgetLimited)return 5;
   for(std::size_t j=0;j<q.steps.size();++j){const auto& z=q.steps[j];ledger<<id<<','<<cap<<','<<j<<','<<z.integral_upper<<','<<z.accumulated_error_upper<<','<<z.affine_leaves<<','<<z.ambiguous_leaves<<','<<z.inner_limited_leaves<<'\n';}
  }
  for(std::size_t k=0;k<=steps.size();++k)for(std::size_t i=0;i<n;++i)traj<<id<<','<<k<<','<<i<<','<<ep[k*n+i]<<'\n';
  for(std::size_t k=0;k<r.steps.size();++k){const auto& s=r.steps[k];audit<<id<<','<<k<<','<<s.intervals<<','<<s.supremum_rate<<','<<s.rectangle_estimate<<','<<s.trapezoid_estimate<<','<<s.accumulated_error_estimate<<'\n';}
  meta<<id<<','<<n<<','<<count<<','<<int(r.status)<<','<<r.row_work<<','<<r.final_error_estimate<<'\n';
 }
 std::cout<<"72 native nonlinear schedules with four rigorous enclosure budgets\n";
}
