#include "toxal/linalg/passive_graph_box.hpp"
#include "csr_exact_dot.hpp"
#include <cmath>
#include <numeric>
#include <algorithm>
#include <limits>
#include <stdexcept>
namespace toxal::linalg {
namespace {
bool valid(GraphBoxInterval p){return std::isfinite(p.low)&&std::isfinite(p.high)&&p.low<=p.high;}
void validate(std::span<const GraphBoxInterval>s,std::span<const GraphBoxLink>e,std::span<const GraphBoxInterval>q){
 if(s.empty()||s.size()!=q.size())throw std::invalid_argument("invalid graph box sizes");
 for(auto a:s)if(!valid(a)||a.low<0)throw std::invalid_argument("invalid sink interval");
 for(auto a:q)if(!valid(a))throw std::invalid_argument("invalid source interval");
 for(auto x:e)if(x.a>=s.size()||x.b>=s.size()||x.a==x.b||!valid(x.conductance)||x.conductance.low<0)throw std::invalid_argument("invalid conductance interval");
}
bool grounded(std::span<const GraphBoxInterval>s,std::span<const GraphBoxLink>e){
 std::vector<std::size_t> p(s.size());std::iota(p.begin(),p.end(),0);
 auto root=[&](std::size_t i){while(p[i]!=i){p[i]=p[p[i]];i=p[i];}return i;};
 for(auto x:e)if(x.conductance.low>0)p[root(x.a)]=root(x.b);
 std::vector<bool> g(s.size());for(std::size_t i=0;i<s.size();++i)if(s[i].low>0)g[root(i)]=true;
 for(std::size_t i=0;i<s.size();++i)if(!g[root(i)])return false;
 return true;
}
using Acc=detail::ExactAccumulator;
int sign(const Acc&a,const Acc&b){auto j=detail::differing_limb_end(a,b);return j==0?0:(a[j-1]>b[j-1]?1:-1);}
double minimum(GraphBoxInterval p,double a,double b=0){return a>=b?p.low:p.high;}
double maximum(GraphBoxInterval p,double a,double b=0){return a>=b?p.high:p.low;}
bool spend(std::size_t&used,std::size_t max,std::size_t n){if(n>max-used)return false;used+=n;return true;}
std::vector<long double> approximate_rows(std::span<const GraphBoxInterval>s,std::span<const GraphBoxLink>e,std::span<const double>x,bool min){
 std::vector<long double> r(x.size());auto select=min?minimum:maximum;
 for(std::size_t i=0;i<x.size();++i)r[i]=(long double)select(s[i],x[i],0)*x[i];
 for(auto a:e){auto i=a.a,j=a.b;auto d=(long double)x[i]-x[j];r[i]+=(long double)select(a.conductance,x[i],x[j])*d;r[j]-=(long double)select(a.conductance,x[j],x[i])*d;}
 return r;
}
}
GraphBoxResult verify_passive_graph_box(std::span<const GraphBoxInterval>s,std::span<const GraphBoxLink>e,
 std::span<const GraphBoxInterval>q,std::span<const double>lo,std::span<const double>hi,std::size_t budget){
 validate(s,e,q);const auto n=s.size();
 if(lo.size()!=n||hi.size()!=n)throw std::invalid_argument("invalid witness sizes");
 for(std::size_t i=0;i<n;++i)if(!std::isfinite(lo[i])||!std::isfinite(hi[i])||lo[i]>hi[i])throw std::invalid_argument("invalid witness");
 GraphBoxResult r;
 if(!spend(r.verification_work,budget,n)||!spend(r.verification_work,budget,e.size())||!spend(r.verification_work,budget,e.size())){
  r.status=GraphBoxStatus::WorkBudget;return r;
 }
 if(!grounded(s,e)){r.status=GraphBoxStatus::Ungrounded;return r;}
 // Store only adjacency indices; exact integer accumulators are per-row.
 std::vector<std::vector<std::size_t>> adj(n);
 for(std::size_t k=0;k<e.size();++k){adj[e[k].a].push_back(k);adj[e[k].b].push_back(k);}
 try{
 for(std::size_t i=0;i<n;++i){
  Acc lp{},ln{},hp{},hn{};
  detail::add_exact_product(lp,ln,maximum(s[i],lo[i]),lo[i]);
  detail::add_exact_product(lp,ln,-1,q[i].low);
  detail::add_exact_product(hp,hn,minimum(s[i],hi[i]),hi[i]);
  detail::add_exact_product(hp,hn,-1,q[i].high);
  for(auto k:adj[i]){
   auto a=e[k];auto j=a.a==i?a.b:a.a;
   auto gl=maximum(a.conductance,lo[i],lo[j]),gh=minimum(a.conductance,hi[i],hi[j]);
   // Never round x_i-x_j before taking the row sign.
   detail::add_exact_product(lp,ln,gl,lo[i]);detail::add_exact_product(lp,ln,-gl,lo[j]);
   detail::add_exact_product(hp,hn,gh,hi[i]);detail::add_exact_product(hp,hn,-gh,hi[j]);
  }
  if(sign(lp,ln)>0||sign(hp,hn)<0){r.status=GraphBoxStatus::WitnessRejected;r.failing_row=i;return r;}
 }
 }catch(const std::overflow_error&){r.status=GraphBoxStatus::Unrepresentable;return r;}
 r.status=GraphBoxStatus::Certified;r.lower.assign(lo.begin(),lo.end());r.upper.assign(hi.begin(),hi.end());return r;
}
GraphBoxResult enclose_passive_graph_box(std::span<const GraphBoxInterval>s,std::span<const GraphBoxLink>e,
 std::span<const GraphBoxInterval>q,const GraphBoxOptions&o){
 validate(s,e,q);GraphBoxResult r;const auto n=s.size();
 if(!spend(r.verification_work,o.maximum_verification_work,n)||!spend(r.verification_work,o.maximum_verification_work,e.size())){
  r.status=GraphBoxStatus::WorkBudget;return r;}
 if(!grounded(s,e)){r.status=GraphBoxStatus::Ungrounded;return r;}
 if(o.maximum_attempts==0){r.status=GraphBoxStatus::WorkBudget;return r;}
 std::vector<double> sm(n),sl(n),qm(n),ones(n,1);
 std::vector<PassiveGraphLink> em,el;
 for(std::size_t i=0;i<n;++i){sm[i]=std::midpoint(s[i].low,s[i].high);sl[i]=s[i].low;qm[i]=std::midpoint(q[i].low,q[i].high);}
 for(auto a:e){auto m=std::midpoint(a.conductance.low,a.conductance.high);if(m>0)em.push_back({a.a,a.b,m});if(a.conductance.low>0)el.push_back({a.a,a.b,a.conductance.low});}
 auto nominal=reduce_passive_graph(sm,em,qm,{},o.factor);
 r.factor_work=nominal.work;
 if(nominal.status!=KronStatus::Reduced){r.status=GraphBoxStatus::FactorUnavailable;return r;}
 auto barrier=reduce_passive_graph(sl,el,ones,{},o.factor);
 if(barrier.work>std::numeric_limits<std::size_t>::max()-r.factor_work){r.status=GraphBoxStatus::WorkBudget;return r;}
 r.factor_work+=barrier.work;
 if(barrier.status!=KronStatus::Reduced){r.status=GraphBoxStatus::FactorUnavailable;return r;}
 std::vector<double>x,w;
 try{x=reconstruct_passive_graph(nominal,{});w=reconstruct_passive_graph(barrier,{});}catch(const std::overflow_error&){r.status=GraphBoxStatus::Unrepresentable;return r;}
 auto a=approximate_rows(s,e,x,true),b=approximate_rows(s,e,x,false),d=approximate_rows(s,e,w,true);
 long double radius=0,load_scale=0;
 for(std::size_t i=0;i<n;++i){
  if(!(w[i]>0)||!(d[i]>0)||!std::isfinite(d[i])||!std::isfinite(a[i])||!std::isfinite(b[i])){
   r.status=GraphBoxStatus::BarrierUnavailable;return r;}
  radius=std::max(radius,std::max((long double)q[i].high-a[i],b[i]-q[i].low)/d[i]);
  load_scale=std::max({load_scale,std::abs((long double)q[i].low),std::abs((long double)q[i].high),std::abs(a[i]),std::abs(b[i])});
 }
 std::vector<double>lo(n),hi(n);
 // Positive inflation is only a proposal heuristic. Exact row verification
 // provides the proof; the initial minimum prevents a zero-radius retry loop.
 radius=std::max(radius*(1+1e-12L),load_scale*0x1p-50L);
 if(radius==0&&load_scale==0){
  auto trial=verify_passive_graph_box(s,e,q,x,x,o.maximum_verification_work-r.verification_work);
  r.verification_work+=trial.verification_work;r.attempts=1;r.status=trial.status;r.failing_row=trial.failing_row;
  if(trial.status==GraphBoxStatus::Certified){r.lower=std::move(trial.lower);r.upper=std::move(trial.upper);}return r;
 }
 for(std::size_t k=0;k<o.maximum_attempts;++k){
  ++r.attempts;
  for(std::size_t i=0;i<n;++i){
   auto z=radius*w[i];lo[i]=std::nextafter(static_cast<double>((long double)x[i]-z),-INFINITY);
   hi[i]=std::nextafter(static_cast<double>((long double)x[i]+z),INFINITY);
   if(!std::isfinite(lo[i])||!std::isfinite(hi[i])){r.status=GraphBoxStatus::Unrepresentable;return r;}
  }
  auto trial=verify_passive_graph_box(s,e,q,lo,hi,o.maximum_verification_work-r.verification_work);
  r.verification_work+=trial.verification_work;r.failing_row=trial.failing_row;r.status=trial.status;
  if(trial.status==GraphBoxStatus::Certified){r.lower=std::move(trial.lower);r.upper=std::move(trial.upper);return r;}
  if(trial.status!=GraphBoxStatus::WitnessRejected)return r;
  radius*=2;
 }
 return r;
}
}
