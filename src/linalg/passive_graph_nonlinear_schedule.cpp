#include "toxal/linalg/passive_graph_nonlinear_schedule.hpp"
#include "csr_exact_dot.hpp"
#include <cmath>
#include <algorithm>
#include <numeric>
#include <limits>
#include <stdexcept>
namespace toxal::linalg {
namespace {
void validate(const NonlinearImplicitStep&s,std::size_t n){
 if(!n||s.mass_rate.size()!=n||s.source.size()!=n||s.sinks.size()!=n)throw std::invalid_argument("invalid implicit graph dimensions");
 for(std::size_t i=0;i<n;++i){auto a=s.sinks[i];if(!std::isfinite(s.mass_rate[i])||s.mass_rate[i]<=0||!std::isfinite(s.source[i])||
 !std::isfinite(a.baseline)||!std::isfinite(a.activated)||!std::isfinite(a.threshold)||a.baseline<0||a.activated<0||a.threshold<0)throw std::invalid_argument("invalid implicit graph coefficient");}
 for(auto e:s.links)if(e.a>=n||e.b>=n||e.a==e.b||!std::isfinite(e.conductance)||e.conductance<=0)throw std::invalid_argument("invalid implicit graph edge");
}
void intervals(std::span<const double>a,std::span<const double>b,std::size_t n){
 if(a.size()!=n||b.size()!=n)throw std::invalid_argument("invalid implicit witness dimensions");
 for(std::size_t i=0;i<n;++i)if(!std::isfinite(a[i])||!std::isfinite(b[i])||a[i]>b[i])throw std::invalid_argument("invalid implicit witness");
}
bool spend(std::size_t&v,std::size_t b,std::size_t n){if(n>b-v)return false;v+=n;return true;}
bool convert(long double a,double&b){b=(double)a;return std::isfinite(a)&&std::isfinite(b)&&(a==0||b!=0);}
using Acc=detail::ExactAccumulator;
int sign(const Acc&a,const Acc&b){auto k=detail::differing_limb_end(a,b);return k==0?0:(a[k-1]>b[k-1]?1:-1);}
NonlinearScheduleStatus exact_gate(const NonlinearImplicitStep&s,std::span<const double>ol,std::span<const double>oh,
 std::span<const double>lo,std::span<const double>hi,std::size_t&work,std::size_t budget){
 auto n=s.sinks.size();
 if(!spend(work,budget,n)||!spend(work,budget,s.links.size())||!spend(work,budget,s.links.size()))return NonlinearScheduleStatus::WorkBudget;
 std::vector<std::vector<std::size_t>>adj(n);for(std::size_t k=0;k<s.links.size();++k){adj[s.links[k].a].push_back(k);adj[s.links[k].b].push_back(k);}
 auto row=[&](std::size_t i,std::span<const double>x,double prev){
  Acc p{},m{};auto a=s.sinks[i];auto v=x[i];
  detail::add_exact_product(p,m,s.mass_rate[i],v);detail::add_exact_product(p,m,-s.mass_rate[i],prev);
  detail::add_exact_product(p,m,a.baseline,v);detail::add_exact_product(p,m,-1,s.source[i]);
  if(v>a.threshold){detail::add_exact_product(p,m,a.activated,v);detail::add_exact_product(p,m,-a.activated,a.threshold);}
  for(auto k:adj[i]){auto e=s.links[k];auto j=e.a==i?e.b:e.a;detail::add_exact_product(p,m,e.conductance,v);detail::add_exact_product(p,m,-e.conductance,x[j]);}
  return sign(p,m);
 };
 try{for(std::size_t i=0;i<n;++i)if(row(i,lo,ol[i])>0||row(i,hi,oh[i])<0)return NonlinearScheduleStatus::WitnessRejected;}
 catch(const std::overflow_error&){return NonlinearScheduleStatus::Unrepresentable;}
 return NonlinearScheduleStatus::Certified;
}
std::vector<long double> residual(const NonlinearImplicitStep&s,std::span<const double>x,std::span<const double>old){
 std::vector<long double>f(x.size());
 for(std::size_t i=0;i<x.size();++i){auto a=s.sinks[i];auto v=(long double)x[i];
  f[i]=(long double)s.mass_rate[i]*(v-old[i])+(long double)a.baseline*v+(long double)a.activated*std::max(v-a.threshold,0.L)-s.source[i];}
 for(auto e:s.links){auto v=(long double)e.conductance*((long double)x[e.a]-x[e.b]);f[e.a]+=v;f[e.b]-=v;}
 return f;
}
bool ledger(const NonlinearImplicitStep&s,std::span<const double>previous,NonlinearImplicitLedger&r){
 auto n=previous.size();r.representative.resize(n);long double a=0,b=0,c=0,d=0,q=0,w=0;
 for(std::size_t i=0;i<n;++i){
  r.representative[i]=std::midpoint(r.lower[i],r.upper[i]);long double x=r.representative[i],y=previous[i],m=s.mass_rate[i],delta=x-y;auto sink=s.sinks[i];
  a+=m*y*y/2;b+=m*x*x/2;c+=m*delta*delta/2;
  d+=(long double)sink.baseline*x*x+(long double)sink.activated*x*std::max(x-sink.threshold,0.L);
  q+=(long double)s.source[i]*x;w=std::max(w,(long double)r.upper[i]-r.lower[i]);
 }
 for(auto e:s.links){auto delta=(long double)r.representative[e.a]-r.representative[e.b];d+=(long double)e.conductance*delta*delta;}
 // The ledger is observational. Reject nonfinite diagnostics rather than
 // silently publishing impossible magnitudes. Zero underflow is permitted.
 auto finite=[](long double v,double&out){out=(double)v;return std::isfinite(v)&&std::isfinite(out);};
 return finite(a,r.quadratic_before)&&finite(b,r.quadratic_after)&&finite(c,r.increment_dissipation)&&finite(d,r.sink_edge_dissipation)&&finite(q,r.source_work)&&finite(b-a+c+d-q,r.balance_defect)&&finite(w,r.maximum_width);
}
}
NonlinearScheduleStatus verify_nonlinear_implicit_step(const NonlinearImplicitStep&s,std::span<const double>ol,std::span<const double>oh,
 std::span<const double>lo,std::span<const double>hi,std::size_t budget){
 auto n=s.sinks.size();validate(s,n);intervals(ol,oh,n);intervals(lo,hi,n);std::size_t work=0;return exact_gate(s,ol,oh,lo,hi,work,budget);
}
NonlinearScheduleResult propagate_nonlinear_implicit_schedule(std::span<const NonlinearImplicitStep>steps,std::span<const double>initial,
 const NonlinearScheduleOptions&o){
 if(initial.empty()||steps.empty())throw std::invalid_argument("empty implicit schedule");
 auto n=initial.size();intervals(initial,initial,n);for(auto& s:steps)validate(s,n);
 NonlinearScheduleResult r;
 if(steps.size()>o.maximum_steps||o.maximum_attempts_per_step==0){r.status=NonlinearScheduleStatus::StepBudget;return r;}
 auto fail=[&](NonlinearScheduleStatus status){r.status=status;r.lower.clear();r.upper.clear();r.steps.clear();return r;};
 std::vector<double>oldlo(initial.begin(),initial.end()),oldhi=oldlo,previous=oldlo;
 for(auto& s:steps){
  auto point=[&](std::span<const double>old,NonlinearGraphResult&result){
   std::vector<ThresholdSink>p=s.sinks;std::vector<double>q(n);
   for(std::size_t i=0;i<n;++i){
    if(!convert((long double)p[i].baseline+s.mass_rate[i],p[i].baseline)||!convert((long double)s.source[i]+(long double)s.mass_rate[i]*old[i],q[i]))return NonlinearScheduleStatus::Unrepresentable;
   }
   auto opt=o.point_solver;opt.maximum_total_factor_work=std::min(opt.maximum_total_factor_work,o.maximum_total_factor_work-r.factor_work);
   opt.maximum_verification_work=std::min(opt.maximum_verification_work,o.maximum_inner_verification_work-r.inner_verification_work);
   result=solve_nonlinear_passive_graph(p,s.links,q,opt);r.factor_work+=result.factor_work;r.inner_verification_work+=result.verification_work;
   if(result.status==NonlinearGraphStatus::WorkBudget)return NonlinearScheduleStatus::WorkBudget;
   if(result.status!=NonlinearGraphStatus::Certified&&result.status!=NonlinearGraphStatus::WideCertified)return NonlinearScheduleStatus::FactorUnavailable;
   return NonlinearScheduleStatus::Certified;
  };
  NonlinearGraphResult a,b;
  auto status=point(oldlo,a);if(status!=NonlinearScheduleStatus::Certified)return fail(status);
  if(oldhi==oldlo)b=a;else{status=point(oldhi,b);if(status!=NonlinearScheduleStatus::Certified)return fail(status);}
  std::vector<double>lo(n),hi(n);for(std::size_t i=0;i<n;++i){lo[i]=std::min(a.lower[i],b.lower[i]);hi[i]=std::max(a.upper[i],b.upper[i]);}
  NonlinearImplicitLedger step;
  auto gate=[&](std::span<const double>x,std::span<const double>y){
   ++step.attempts;auto g=exact_gate(s,oldlo,oldhi,x,y,r.outer_verification_work,o.maximum_outer_verification_work);
   if(g==NonlinearScheduleStatus::Certified){step.lower.assign(x.begin(),x.end());step.upper.assign(y.begin(),y.end());}return g;
  };
  status=gate(lo,hi);
  if(status==NonlinearScheduleStatus::WitnessRejected&&step.attempts<o.maximum_attempts_per_step){
   auto f=residual(s,lo,oldlo),g=residual(s,hi,oldhi);long double dl=0,du=0,scale=0;
   for(std::size_t i=0;i<n;++i){
    long double d=(long double)s.mass_rate[i]+s.sinks[i].baseline;
    if(!std::isfinite(d)||!std::isfinite(f[i])||!std::isfinite(g[i]))return fail(NonlinearScheduleStatus::Unrepresentable);
    dl=std::max(dl,f[i]/d);du=std::max(du,-g[i]/d);scale=std::max({scale,std::abs((long double)lo[i]),std::abs((long double)hi[i])});}
   dl=std::max(dl*(1+1e-12L),scale*0x1p-50L);du=std::max(du*(1+1e-12L),scale*0x1p-50L);
   if(dl==0)dl=std::numeric_limits<long double>::min();
   if(du==0)du=std::numeric_limits<long double>::min();
   std::vector<double>x(n),y(n);
   while(status==NonlinearScheduleStatus::WitnessRejected&&step.attempts<o.maximum_attempts_per_step){
    for(std::size_t i=0;i<n;++i){
     x[i]=std::nextafter((double)((long double)lo[i]-dl),-INFINITY);y[i]=std::nextafter((double)((long double)hi[i]+du),INFINITY);
     if(!std::isfinite(x[i])||!std::isfinite(y[i]))return fail(NonlinearScheduleStatus::Unrepresentable);}
    status=gate(x,y);dl*=2;du*=2;
   }
  }
  if(status!=NonlinearScheduleStatus::Certified)return fail(status);
  if(!ledger(s,previous,step))return fail(NonlinearScheduleStatus::Unrepresentable);
  oldlo=step.lower;oldhi=step.upper;previous=step.representative;r.steps.push_back(std::move(step));++r.completed_steps;
 }
 r.lower=std::move(oldlo);r.upper=std::move(oldhi);r.status=NonlinearScheduleStatus::Certified;return r;
}
}
