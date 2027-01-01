#include "toxal/linalg/passive_graph_nonlinear.hpp"
#include "csr_exact_dot.hpp"
#include <cmath>
#include <numeric>
#include <algorithm>
#include <limits>
#include <stdexcept>
namespace toxal::linalg {
namespace {
void validate(std::span<const ThresholdSink>s,std::span<const PassiveGraphLink>e,std::span<const double>q){
 if(s.empty()||s.size()!=q.size())throw std::invalid_argument("invalid nonlinear graph dimensions");
 for(auto i:s)if(!std::isfinite(i.baseline)||!std::isfinite(i.activated)||!std::isfinite(i.threshold)||i.baseline<0||i.activated<0||i.threshold<0)
  throw std::invalid_argument("invalid passive nonlinear sink");
 for(auto x:q)if(!std::isfinite(x))throw std::invalid_argument("invalid nonlinear source");
 for(auto a:e)if(a.a>=s.size()||a.b>=s.size()||a.a==a.b||!std::isfinite(a.conductance)||a.conductance<=0)throw std::invalid_argument("invalid nonlinear edge");
}
bool grounded(std::span<const ThresholdSink>s,std::span<const PassiveGraphLink>e){
 std::vector<std::size_t>p(s.size());std::iota(p.begin(),p.end(),0);
 auto root=[&](std::size_t i){while(p[i]!=i){p[i]=p[p[i]];i=p[i];}return i;};
 for(auto a:e)p[root(a.a)]=root(a.b);
 std::vector<bool>g(s.size());for(std::size_t i=0;i<s.size();++i)if(s[i].baseline>0)g[root(i)]=true;
 for(std::size_t i=0;i<s.size();++i)if(!g[root(i)])return false;
 return true;
}
bool spend(std::size_t&u,std::size_t b,std::size_t n){if(n>b-u)return false;u+=n;return true;}
using Acc=detail::ExactAccumulator;
int sign(const Acc&a,const Acc&b){auto k=detail::differing_limb_end(a,b);return k==0?0:(a[k-1]>b[k-1]?1:-1);}
void sink_exact(Acc&p,Acc&n,ThresholdSink s,double x,double q){
 detail::add_exact_product(p,n,s.baseline,x);detail::add_exact_product(p,n,-1,q);
 if(x>s.threshold){detail::add_exact_product(p,n,s.activated,x);detail::add_exact_product(p,n,-s.activated,s.threshold);}
}
double relative_width(std::span<const double> lo,std::span<const double>hi){
 long double v=0;for(std::size_t i=0;i<lo.size();++i){auto d=std::max({1.L,std::abs((long double)lo[i]),std::abs((long double)hi[i])});v=std::max(v,(long double)hi[i]/d-(long double)lo[i]/d);}return (double)v;
}
bool convert(long double a,double& b){b=(double)a;return std::isfinite(a)&&std::isfinite(b)&&(a==0||b!=0);}
std::vector<long double> evaluate(std::span<const ThresholdSink>s,std::span<const PassiveGraphLink>e,std::span<const double>q,std::span<const double>x,bool nonlinear){
 std::vector<long double>f(s.size());
 for(std::size_t i=0;i<s.size();++i){f[i]=(long double)s[i].baseline*x[i]-q[i];
  if(nonlinear&&x[i]>s[i].threshold)f[i]+=(long double)s[i].activated*((long double)x[i]-s[i].threshold);}
 for(auto a:e){auto v=(long double)a.conductance*((long double)x[a.a]-x[a.b]);f[a.a]+=v;f[a.b]-=v;}
 return f;
}
}
NonlinearGraphResult verify_nonlinear_passive_graph(std::span<const ThresholdSink>s,std::span<const PassiveGraphLink>e,
 std::span<const double>q,std::span<const double>lo,std::span<const double>hi,std::size_t budget){
 validate(s,e,q);NonlinearGraphResult r;auto n=s.size();
 if(lo.size()!=n||hi.size()!=n)throw std::invalid_argument("invalid nonlinear witness sizes");
 for(std::size_t i=0;i<n;++i)if(!std::isfinite(lo[i])||!std::isfinite(hi[i])||lo[i]>hi[i])throw std::invalid_argument("invalid nonlinear witness");
 if(!spend(r.verification_work,budget,n)||!spend(r.verification_work,budget,e.size())||!spend(r.verification_work,budget,e.size())){r.status=NonlinearGraphStatus::WorkBudget;return r;}
 if(!grounded(s,e)){r.status=NonlinearGraphStatus::Ungrounded;return r;}
 std::vector<std::vector<std::size_t>>adj(n);for(std::size_t k=0;k<e.size();++k){adj[e[k].a].push_back(k);adj[e[k].b].push_back(k);}
 try{
 for(std::size_t i=0;i<n;++i){
  Acc lp{},ln{},hp{},hn{};sink_exact(lp,ln,s[i],lo[i],q[i]);sink_exact(hp,hn,s[i],hi[i],q[i]);
  for(auto k:adj[i]){auto a=e[k];auto j=a.a==i?a.b:a.a;
   detail::add_exact_product(lp,ln,a.conductance,lo[i]);detail::add_exact_product(lp,ln,-a.conductance,lo[j]);
   detail::add_exact_product(hp,hn,a.conductance,hi[i]);detail::add_exact_product(hp,hn,-a.conductance,hi[j]);}
  if(sign(lp,ln)>0||sign(hp,hn)<0)return r;
 }
 }catch(const std::overflow_error&){r.status=NonlinearGraphStatus::Unrepresentable;return r;}
 r.status=NonlinearGraphStatus::Certified;r.lower.assign(lo.begin(),lo.end());r.upper.assign(hi.begin(),hi.end());r.relative_width=relative_width(lo,hi);return r;
}
NonlinearGraphResult solve_nonlinear_passive_graph(std::span<const ThresholdSink>s,std::span<const PassiveGraphLink>e,
 std::span<const double>q,const NonlinearGraphOptions&o){
 validate(s,e,q);if(!std::isfinite(o.relative_width_tolerance)||o.relative_width_tolerance<0)throw std::invalid_argument("invalid nonlinear tolerance");
 NonlinearGraphResult r;auto n=s.size();
 if(!grounded(s,e)){r.status=NonlinearGraphStatus::Ungrounded;return r;}
 std::vector<double>baseline(n),x,zero(n),one(n,1),w;
 for(std::size_t i=0;i<n;++i)baseline[i]=s[i].baseline;
 auto solve=[&](std::span<const double>b,std::span<const double>load,std::vector<double>&out){
  auto fo=o.factor;fo.maximum_work=std::min(fo.maximum_work,o.maximum_total_factor_work-r.factor_work);
  auto f=reduce_passive_graph(b,e,load,{},fo);r.factor_work+=f.work;
  if(f.status!=KronStatus::Reduced){r.status=f.status==KronStatus::WorkBudget?NonlinearGraphStatus::WorkBudget:NonlinearGraphStatus::FactorUnavailable;return false;}
  try{out=reconstruct_passive_graph(f,{});}catch(const std::overflow_error&){r.status=NonlinearGraphStatus::Unrepresentable;return false;}
  return true;
 };
 if(o.maximum_iterations==0||o.maximum_certificate_attempts==0){r.status=NonlinearGraphStatus::WorkBudget;return r;}
 if(!solve(baseline,q,x))return r;
 std::vector<bool>active(n);
 auto mask=[&](std::span<const double>v){std::vector<bool>a(n);for(std::size_t i=0;i<n;++i)a[i]=s[i].activated>0&&v[i]>s[i].threshold;return a;};
 bool stable=false;
 for(std::size_t k=0;k<o.maximum_iterations;++k){
  ++r.iterations;active=mask(x);
  if(k==0&&std::none_of(active.begin(),active.end(),[](bool a){return a;})){stable=true;break;}
  std::vector<double>b=baseline,load(q.begin(),q.end()),v;
  for(std::size_t i=0;i<n;++i)if(active[i]){
   if(!convert((long double)b[i]+s[i].activated,b[i])||!convert((long double)q[i]+(long double)s[i].activated*s[i].threshold,load[i])){
    r.status=NonlinearGraphStatus::Unrepresentable;return r;}
  }
  if(!solve(b,load,v))return r;
  auto next=mask(v);
  x=std::move(v);
  if(next==active){stable=true;break;}
 }
 if(!stable){r.status=NonlinearGraphStatus::IterationLimit;return r;}
 auto f=evaluate(s,e,q,x,true);
 long double maxr=0,load_scale=0;for(std::size_t i=0;i<n;++i){if(!std::isfinite(f[i])){r.status=NonlinearGraphStatus::Unrepresentable;return r;}
  maxr=std::max(maxr,std::abs(f[i]));load_scale=std::max(load_scale,std::abs((long double)q[i]));}
 r.observed_maximum_residual=(double)maxr;
 if(!std::isfinite(r.observed_maximum_residual)){r.status=NonlinearGraphStatus::Unrepresentable;return r;}
 auto accept=[&](std::span<const double>lo,std::span<const double>hi)->bool{
  ++r.certificate_attempts;
  auto c=verify_nonlinear_passive_graph(s,e,q,lo,hi,o.maximum_verification_work-r.verification_work);
  r.verification_work+=c.verification_work;r.status=c.status;
  if(c.status!=NonlinearGraphStatus::Certified)return false;
  r.lower=std::move(c.lower);r.upper=std::move(c.upper);r.field=x;r.relative_width=c.relative_width;
  auto a=mask(x);r.activated_nodes=std::count(a.begin(),a.end(),true);
  if(r.relative_width>o.relative_width_tolerance||(o.relative_width_tolerance==0&&r.lower!=r.upper))r.status=NonlinearGraphStatus::WideCertified;
  return true;
 };
 if(accept(x,x))return r;
 if(r.status!=NonlinearGraphStatus::WitnessRejected||r.certificate_attempts>=o.maximum_certificate_attempts)return r;
 if(!solve(baseline,one,w))return r;
 auto d=evaluate(s,e,zero,w,false);
 long double radius=0;
 for(std::size_t i=0;i<n;++i){if(!(w[i]>0)||!(d[i]>0)||!std::isfinite(d[i])){r.status=NonlinearGraphStatus::WitnessRejected;return r;}
  radius=std::max(radius,std::abs(f[i])/d[i]);}
 radius=std::max(radius*(1+1e-12L),load_scale*0x1p-50L);
 if(radius<=0)radius=std::numeric_limits<long double>::min();
 std::vector<double>lo(n),hi(n);
 while(r.certificate_attempts<o.maximum_certificate_attempts){
  for(std::size_t i=0;i<n;++i){
   lo[i]=std::nextafter((double)((long double)x[i]-radius*w[i]),-INFINITY);
   hi[i]=std::nextafter((double)((long double)x[i]+radius*w[i]),INFINITY);
   if(!std::isfinite(lo[i])||!std::isfinite(hi[i])){r.status=NonlinearGraphStatus::Unrepresentable;return r;}
  }
  if(accept(lo,hi))return r;
  if(r.status!=NonlinearGraphStatus::WitnessRejected)return r;
  radius*=2;
 }
 return r;
}
}
