#include "toxal/linalg/passive_graph_nonlinear_box.hpp"
#include "csr_exact_dot.hpp"
#include <cmath>
#include <numeric>
#include <algorithm>
#include <limits>
#include <stdexcept>
namespace toxal::linalg {
namespace {
bool valid(GraphBoxInterval a){return std::isfinite(a.low)&&std::isfinite(a.high)&&a.low<=a.high;}
bool nonnegative(GraphBoxInterval a){return valid(a)&&a.low>=0;}
void validate(std::span<const ThresholdSinkBox>s,std::span<const GraphBoxLink>e,std::span<const GraphBoxInterval>q){
 if(s.empty()||s.size()!=q.size())throw std::invalid_argument("invalid nonlinear box dimensions");
 for(auto a:s)if(!nonnegative(a.baseline)||!nonnegative(a.activated)||!nonnegative(a.threshold))throw std::invalid_argument("invalid threshold sink box");
 for(auto a:q)if(!valid(a))throw std::invalid_argument("invalid source box");
 for(auto a:e)if(a.a>=s.size()||a.b>=s.size()||a.a==a.b||!nonnegative(a.conductance))throw std::invalid_argument("invalid edge box");
}
bool grounded(std::span<const ThresholdSinkBox>s,std::span<const GraphBoxLink>e){
 std::vector<std::size_t>p(s.size());std::iota(p.begin(),p.end(),0);
 auto root=[&](std::size_t i){while(i!=p[i]){p[i]=p[p[i]];i=p[i];}return i;};
 for(auto a:e)if(a.conductance.low>0)p[root(a.a)]=root(a.b);
 std::vector<bool>g(s.size());for(std::size_t i=0;i<s.size();++i)if(s[i].baseline.low>0)g[root(i)]=true;
 for(std::size_t i=0;i<s.size();++i)if(!g[root(i)])return false;
 return true;
}
bool spend(std::size_t&u,std::size_t b,std::size_t x){if(x>b-u)return false;u+=x;return true;}
double choose(GraphBoxInterval a,double x,double y,bool min){return (x>=y)==min?a.low:a.high;}
double mid(GraphBoxInterval a){return std::midpoint(a.low,a.high);}
using Acc=detail::ExactAccumulator;
int sign(const Acc&a,const Acc&b){auto k=detail::differing_limb_end(a,b);return k==0?0:(a[k-1]>b[k-1]?1:-1);}
void robust_sink(Acc&p,Acc&n,ThresholdSinkBox s,GraphBoxInterval q,double x,bool min){
 double h=min?s.activated.low:s.activated.high,t=min?s.threshold.high:s.threshold.low;
 detail::add_exact_product(p,n,choose(s.baseline,x,0,min),x);
 detail::add_exact_product(p,n,-1,min?q.high:q.low);
 if(x>t){detail::add_exact_product(p,n,h,x);detail::add_exact_product(p,n,-h,t);}
}
std::vector<long double> evaluate(std::span<const ThresholdSinkBox>s,std::span<const GraphBoxLink>e,std::span<const GraphBoxInterval>q,std::span<const double>x,bool min,bool baseline_only){
 std::vector<long double>r(x.size());
 for(std::size_t i=0;i<x.size();++i){auto a=s[i];r[i]=(long double)choose(a.baseline,x[i],0,min)*x[i];
  if(!baseline_only){auto h=min?a.activated.low:a.activated.high,t=min?a.threshold.high:a.threshold.low;r[i]-=min?q[i].high:q[i].low;
   if(x[i]>t)r[i]+=(long double)h*((long double)x[i]-t);}}
 for(auto a:e){auto i=a.a,j=a.b;auto d=(long double)x[i]-x[j];r[i]+=(long double)choose(a.conductance,x[i],x[j],min)*d;r[j]-=(long double)choose(a.conductance,x[j],x[i],min)*d;}
 return r;
}
}
NonlinearBoxResult verify_nonlinear_graph_box(std::span<const ThresholdSinkBox>s,std::span<const GraphBoxLink>e,
 std::span<const GraphBoxInterval>q,std::span<const double>lo,std::span<const double>hi,std::size_t budget){
 validate(s,e,q);auto n=s.size();NonlinearBoxResult r;
 if(lo.size()!=n||hi.size()!=n)throw std::invalid_argument("invalid nonlinear box witness dimensions");
 for(std::size_t i=0;i<n;++i)if(!std::isfinite(lo[i])||!std::isfinite(hi[i])||lo[i]>hi[i])throw std::invalid_argument("invalid nonlinear box witness");
 if(!spend(r.outer_verification_work,budget,n)||!spend(r.outer_verification_work,budget,e.size())||!spend(r.outer_verification_work,budget,e.size())){r.status=NonlinearBoxStatus::WorkBudget;return r;}
 if(!grounded(s,e)){r.status=NonlinearBoxStatus::Ungrounded;return r;}
 std::vector<std::vector<std::size_t>>adj(n);for(std::size_t k=0;k<e.size();++k){adj[e[k].a].push_back(k);adj[e[k].b].push_back(k);}
 try{
 for(std::size_t i=0;i<n;++i){
  Acc lp{},ln{},hp{},hn{};
  robust_sink(lp,ln,s[i],q[i],lo[i],false);robust_sink(hp,hn,s[i],q[i],hi[i],true);
  for(auto k:adj[i]){auto a=e[k];auto j=a.a==i?a.b:a.a;
   auto gl=choose(a.conductance,lo[i],lo[j],false),gh=choose(a.conductance,hi[i],hi[j],true);
   detail::add_exact_product(lp,ln,gl,lo[i]);detail::add_exact_product(lp,ln,-gl,lo[j]);
   detail::add_exact_product(hp,hn,gh,hi[i]);detail::add_exact_product(hp,hn,-gh,hi[j]);}
  if(sign(lp,ln)>0||sign(hp,hn)<0)return r;
 }
 }catch(const std::overflow_error&){r.status=NonlinearBoxStatus::Unrepresentable;return r;}
 r.status=NonlinearBoxStatus::Certified;r.lower.assign(lo.begin(),lo.end());r.upper.assign(hi.begin(),hi.end());
 long double w=0;for(std::size_t i=0;i<n;++i)w=std::max(w,(long double)hi[i]-lo[i]);r.maximum_width=(double)w;return r;
}
NonlinearBoxResult enclose_nonlinear_graph_box(std::span<const ThresholdSinkBox>s,std::span<const GraphBoxLink>e,
 std::span<const GraphBoxInterval>q,const NonlinearBoxOptions&o){
 validate(s,e,q);NonlinearBoxResult r;auto n=s.size();
 if(!grounded(s,e)){r.status=NonlinearBoxStatus::Ungrounded;return r;}
 if(o.maximum_attempts==0){r.status=NonlinearBoxStatus::WorkBudget;return r;}
 std::vector<PassiveGraphLink>em,el;for(auto a:e){auto m=mid(a.conductance);if(m>0)em.push_back({a.a,a.b,m});if(a.conductance.low>0)el.push_back({a.a,a.b,a.conductance.low});}
 auto anchor=[&](int side,std::span<const double>reference){
  std::vector<ThresholdSink>p(n);std::vector<double>load(n);
  for(std::size_t i=0;i<n;++i){auto a=s[i];
   if(side==0){p[i]={mid(a.baseline),mid(a.activated),mid(a.threshold)};load[i]=mid(q[i]);}
   else if(side<0){p[i]={choose(a.baseline,reference[i],0,false),a.activated.high,a.threshold.low};load[i]=q[i].low;}
   else{p[i]={choose(a.baseline,reference[i],0,true),a.activated.low,a.threshold.high};load[i]=q[i].high;}
  }
  auto opt=o.anchors;opt.maximum_total_factor_work=std::min(opt.maximum_total_factor_work,o.maximum_total_factor_work-r.factor_work);
  opt.maximum_verification_work=std::min(opt.maximum_verification_work,o.maximum_inner_verification_work-r.inner_verification_work);
  ++r.anchor_solves;auto a=solve_nonlinear_passive_graph(p,em,load,opt);
  r.factor_work+=a.factor_work;r.inner_verification_work+=a.verification_work;
  if(a.status!=NonlinearGraphStatus::Certified&&a.status!=NonlinearGraphStatus::WideCertified)
   r.status=a.status==NonlinearGraphStatus::WorkBudget?NonlinearBoxStatus::WorkBudget:NonlinearBoxStatus::AnchorUnavailable;
  return a;
 };
 auto nominal=anchor(0,{});if(nominal.field.empty())return r;
 auto lower=anchor(-1,nominal.field);if(lower.field.empty())return r;
 auto upper=anchor(1,nominal.field);if(upper.field.empty())return r;
 std::vector<double>lo(n),hi(n);for(std::size_t i=0;i<n;++i){lo[i]=std::min(lower.lower[i],upper.lower[i]);hi[i]=std::max(lower.upper[i],upper.upper[i]);}
 auto accept=[&](std::span<const double>a,std::span<const double>b){
  ++r.attempts;auto v=verify_nonlinear_graph_box(s,e,q,a,b,o.maximum_outer_verification_work-r.outer_verification_work);
  r.outer_verification_work+=v.outer_verification_work;r.status=v.status;
  if(v.status==NonlinearBoxStatus::Certified){r.lower=std::move(v.lower);r.upper=std::move(v.upper);r.maximum_width=v.maximum_width;return true;}
  return false;
 };
 if(accept(lo,hi))return r;
 if(r.status!=NonlinearBoxStatus::WitnessRejected||r.attempts>=o.maximum_attempts)return r;
 std::vector<double>baseline(n),ones(n,1);for(std::size_t i=0;i<n;++i)baseline[i]=s[i].baseline.low;
 auto fo=o.anchors.factor;fo.maximum_work=std::min(fo.maximum_work,o.maximum_total_factor_work-r.factor_work);
 auto bf=reduce_passive_graph(baseline,el,ones,{},fo);r.factor_work+=bf.work;
 if(bf.status!=KronStatus::Reduced){r.status=bf.status==KronStatus::WorkBudget?NonlinearBoxStatus::WorkBudget:NonlinearBoxStatus::BarrierUnavailable;return r;}
 std::vector<double>w;try{w=reconstruct_passive_graph(bf,{});}catch(const std::overflow_error&){r.status=NonlinearBoxStatus::Unrepresentable;return r;}
 auto l=evaluate(s,e,q,lo,false,false),h=evaluate(s,e,q,hi,true,false),d=evaluate(s,e,q,w,true,true);
 long double rl=0,rh=0,scale=0;
 for(std::size_t i=0;i<n;++i){
  if(!(w[i]>0)||!(d[i]>0)||!std::isfinite(d[i])||!std::isfinite(l[i])||!std::isfinite(h[i])){r.status=NonlinearBoxStatus::BarrierUnavailable;return r;}
  rl=std::max(rl,l[i]/d[i]);rh=std::max(rh,-h[i]/d[i]);scale=std::max({scale,std::abs((long double)q[i].low),std::abs((long double)q[i].high),std::abs(l[i]),std::abs(h[i])});
 }
 rl=std::max(rl*(1+1e-12L),scale*0x1p-50L);rh=std::max(rh*(1+1e-12L),scale*0x1p-50L);
 if(rl==0)rl=std::numeric_limits<long double>::min();
 if(rh==0)rh=std::numeric_limits<long double>::min();
 std::vector<double>a(n),b(n);
 while(r.attempts<o.maximum_attempts){
  for(std::size_t i=0;i<n;++i){
   a[i]=std::nextafter((double)((long double)lo[i]-rl*w[i]),-INFINITY);b[i]=std::nextafter((double)((long double)hi[i]+rh*w[i]),INFINITY);
   if(!std::isfinite(a[i])||!std::isfinite(b[i])){r.status=NonlinearBoxStatus::Unrepresentable;return r;}
  }
  if(accept(a,b))return r;
  if(r.status!=NonlinearBoxStatus::WitnessRejected)return r;
  rl*=2;rh*=2;
 }
 return r;
}
}
