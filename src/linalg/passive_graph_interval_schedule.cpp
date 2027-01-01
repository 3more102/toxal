#include "toxal/linalg/passive_graph_interval_schedule.hpp"
#include "csr_exact_dot.hpp"
#include <cmath>
#include <algorithm>
#include <numeric>
#include <limits>
#include <stdexcept>
namespace toxal::linalg {
namespace {
bool valid(GraphBoxInterval a){return std::isfinite(a.low)&&std::isfinite(a.high)&&a.low<=a.high;}
bool positive(GraphBoxInterval a){return valid(a)&&a.low>0;}
bool nonnegative(GraphBoxInterval a){return valid(a)&&a.low>=0;}
void validate(const IntervalImplicitGraphStep&s,std::size_t n){
 if(!n||s.mass_rate.size()!=n||s.sinks.size()!=n||s.source.size()!=n)throw std::invalid_argument("invalid interval step dimensions");
 for(std::size_t i=0;i<n;++i){auto a=s.sinks[i];if(!positive(s.mass_rate[i])||!valid(s.source[i])||!nonnegative(a.baseline)||!nonnegative(a.activated)||!nonnegative(a.threshold))throw std::invalid_argument("invalid interval implicit coefficient");}
 for(auto e:s.links)if(e.a>=n||e.b>=n||e.a==e.b||!nonnegative(e.conductance))throw std::invalid_argument("invalid interval implicit edge");
}
void intervals(std::span<const double>a,std::span<const double>b,std::size_t n){
 if(a.size()!=n||b.size()!=n)throw std::invalid_argument("invalid interval step witness length");
 for(std::size_t i=0;i<n;++i)if(!std::isfinite(a[i])||!std::isfinite(b[i])||a[i]>b[i])throw std::invalid_argument("invalid interval step witness");
}
bool spend(std::size_t&u,std::size_t b,std::size_t n){if(n>b-u)return false;u+=n;return true;}
double select(GraphBoxInterval a,double x,double y,bool min){return (x>=y)==min?a.low:a.high;}
using Acc=detail::ExactAccumulator;
int sign(const Acc&a,const Acc&b){auto k=detail::differing_limb_end(a,b);return k==0?0:(a[k-1]>b[k-1]?1:-1);}
using Adjacency=std::vector<std::vector<std::size_t>>;
Adjacency adjacency(const IntervalImplicitGraphStep&s){
 Adjacency a(s.sinks.size());for(std::size_t k=0;k<s.links.size();++k){a[s.links[k].a].push_back(k);a[s.links[k].b].push_back(k);}return a;
}
bool row(const IntervalImplicitGraphStep&s,const Adjacency&adj,std::span<const double>x,double old,std::size_t i,bool lower){
 Acc p{},n{};bool min=!lower;auto a=s.sinks[i];double v=x[i],m=select(s.mass_rate[i],v,old,min);
 detail::add_exact_product(p,n,m,v);detail::add_exact_product(p,n,-m,old);
 detail::add_exact_product(p,n,select(a.baseline,v,0,min),v);detail::add_exact_product(p,n,-1,min?s.source[i].high:s.source[i].low);
 double h=min?a.activated.low:a.activated.high,t=min?a.threshold.high:a.threshold.low;
 if(v>t){detail::add_exact_product(p,n,h,v);detail::add_exact_product(p,n,-h,t);}
 for(auto k:adj[i]){auto e=s.links[k];auto j=e.a==i?e.b:e.a;auto g=select(e.conductance,v,x[j],min);
  detail::add_exact_product(p,n,g,v);detail::add_exact_product(p,n,-g,x[j]);}
 return lower?sign(p,n)<=0:sign(p,n)>=0;
}
IntervalScheduleStatus gate(const IntervalImplicitGraphStep&s,const Adjacency&adj,
 std::span<const double>ol,std::span<const double>oh,std::span<const double>lo,std::span<const double>hi,std::size_t&work,std::size_t budget){
 if(!spend(work,budget,adj.size())||!spend(work,budget,s.links.size())||!spend(work,budget,s.links.size()))return IntervalScheduleStatus::WorkBudget;
 try{for(std::size_t i=0;i<adj.size();++i)if(!row(s,adj,lo,ol[i],i,true)||!row(s,adj,hi,oh[i],i,false))return IntervalScheduleStatus::WitnessRejected;}
 catch(const std::overflow_error&){return IntervalScheduleStatus::Unrepresentable;}
 return IntervalScheduleStatus::Certified;
}
}
IntervalScheduleStatus verify_interval_implicit_step(const IntervalImplicitGraphStep&s,std::span<const double>ol,std::span<const double>oh,
 std::span<const double>lo,std::span<const double>hi,std::size_t budget){
 auto n=s.sinks.size();validate(s,n);intervals(ol,oh,n);intervals(lo,hi,n);std::size_t work=0;
 return gate(s,adjacency(s),ol,oh,lo,hi,work,budget);
}
IntervalScheduleResult propagate_interval_implicit_schedule(std::span<const IntervalImplicitGraphStep>steps,
 std::span<const double>initial_lo,std::span<const double>initial_hi,const IntervalScheduleOptions&o){
 if(steps.empty()||initial_lo.empty())throw std::invalid_argument("empty interval schedule");
 auto n=initial_lo.size();intervals(initial_lo,initial_hi,n);for(auto& s:steps)validate(s,n);
 IntervalScheduleResult r;
 if(steps.size()>o.maximum_steps||o.maximum_seed_attempts==0){r.status=IntervalScheduleStatus::StepBudget;return r;}
 auto fail=[&](IntervalScheduleStatus status){r.status=status;r.steps.clear();r.lower.clear();r.upper.clear();return r;};
 std::vector<double>ol(initial_lo.begin(),initial_lo.end()),oh(initial_hi.begin(),initial_hi.end());
 for(auto&s:steps){
  auto adj=adjacency(s);long double L=0,H=0;
  for(std::size_t i=0;i<n;++i){
   L=std::min(L,(long double)ol[i]+std::min((long double)s.source[i].low,0.L)/s.mass_rate[i].low);
   H=std::max(H,(long double)oh[i]+std::max((long double)s.source[i].high,0.L)/s.mass_rate[i].low);}
  IntervalImplicitLedger step;
  IntervalScheduleStatus status=IntervalScheduleStatus::WitnessRejected;
  for(std::size_t k=0;k<o.maximum_seed_attempts;++k){
   ++step.seed_attempts;double l=(double)L,h=(double)H;
   if(!std::isfinite(l)||!std::isfinite(h))return fail(IntervalScheduleStatus::Unrepresentable);
   step.seed_lower=l;step.seed_upper=h;step.lower.assign(n,l);step.upper.assign(n,h);
   status=gate(s,adj,ol,oh,step.lower,step.upper,r.verification_work,o.maximum_verification_work);
   if(status==IntervalScheduleStatus::Certified)break;
   if(status!=IntervalScheduleStatus::WitnessRejected)return fail(status);
   // Numerically outward proposal; exact gate independently decides.
   long double scale=std::max({std::abs(L),std::abs(H),std::numeric_limits<long double>::min()});
   L-=scale*0x1p-48L;H+=scale*0x1p-48L;
   if((double)L==l)L=std::nextafter(l,-INFINITY);
   if((double)H==h)H=std::nextafter(h,INFINITY);
  }
  if(status!=IntervalScheduleStatus::Certified)return fail(status);
  try{
  for(std::size_t t=0;t<o.maximum_sweeps_per_step&&!r.tightening_limited;++t){
   ++step.sweeps;bool changed=false;
   for(std::size_t i=0;i<n&&!r.tightening_limited;++i)for(bool lower:{true,false}){
    auto& x=lower?step.lower:step.upper;auto prev=lower?ol[i]:oh[i];
    double a=step.lower[i],b=step.upper[i];
    for(std::size_t k=0;k<o.bisections_per_node;++k){
     double m=std::midpoint(a,b);if(!(a<m&&m<b))break;
     if(r.row_checks>=o.maximum_row_checks||r.cuts>=o.maximum_cuts){r.tightening_limited=true;break;}
     double old=x[i];x[i]=m;++r.row_checks;
     // Inward coordinate change can only improve every other row.
     if(row(s,adj,x,prev,i,lower)){step.proof.push_back({i,lower,m});++r.cuts;changed=true;if(lower)a=m;else b=m;}
     else{x[i]=old;if(lower)b=m;else a=m;}
    }
    if(r.tightening_limited)break;
   }
   if(!changed)break;
  }
  }catch(const std::overflow_error&){return fail(IntervalScheduleStatus::Unrepresentable);}
  // Every accepted cut preserves the global exact initial witness even
  // if the tightening budget was exhausted; repeat the full sign gate.
  status=gate(s,adj,ol,oh,step.lower,step.upper,r.verification_work,o.maximum_verification_work);
  if(status!=IntervalScheduleStatus::Certified)return fail(status);
  ol=step.lower;oh=step.upper;r.steps.push_back(std::move(step));++r.completed_steps;
 }
 r.lower=std::move(ol);r.upper=std::move(oh);r.status=IntervalScheduleStatus::Certified;return r;
}
}
