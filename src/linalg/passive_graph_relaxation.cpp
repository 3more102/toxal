#include "toxal/linalg/passive_graph_relaxation.hpp"
#include "csr_exact_dot.hpp"
#include <cmath>
#include <cfenv>
#include <algorithm>
#include <numeric>
#include <limits>
#include <stdexcept>
namespace toxal::linalg {
namespace {
void validate(std::span<const double>c,std::span<const double>s,std::span<const PassiveGraphLink>e){
 if(c.empty()||c.size()!=s.size()||std::fegetround()!=FE_TONEAREST)throw std::invalid_argument("invalid relaxation dimensions/rounding");
 for(std::size_t i=0;i<c.size();++i)if(!std::isfinite(c[i])||c[i]<=0||!std::isfinite(s[i])||s[i]<0)throw std::invalid_argument("invalid relaxation capacity/sink");
 for(auto a:e)if(a.a>=c.size()||a.b>=c.size()||a.a==a.b||!std::isfinite(a.conductance)||a.conductance<=0)throw std::invalid_argument("invalid relaxation edge");
}
struct Components {std::vector<std::size_t> ids;std::size_t count{};bool grounded{true};};
Components components(std::span<const double>s,std::span<const PassiveGraphLink>e){
 auto n=s.size();std::vector<std::size_t>p(n),rootid(n,n);std::iota(p.begin(),p.end(),0);
 auto root=[&](std::size_t i){while(i!=p[i]){p[i]=p[p[i]];i=p[i];}return i;};
 for(auto a:e)p[root(a.a)]=root(a.b);
 Components r;r.ids.resize(n);for(std::size_t i=0;i<n;++i){auto j=root(i);if(rootid[j]==n)rootid[j]=r.count++;r.ids[i]=rootid[j];}
 std::vector<bool>g(r.count);for(std::size_t i=0;i<n;++i)if(s[i]>0)g[r.ids[i]]=true;
 r.grounded=std::all_of(g.begin(),g.end(),[](bool a){return a;});return r;
}
bool spend(std::size_t&u,std::size_t b,std::size_t n){if(n>b-u)return false;u+=n;return true;}
using Acc=detail::ExactAccumulator;
int sign(const Acc&a,const Acc&b){auto k=detail::differing_limb_end(a,b);return k==0?0:(a[k-1]>b[k-1]?1:-1);}
bool outward(Acc p,Acc n,RelaxationInterval& r){
 double v=detail::round_exact_difference(p,n);if(!std::isfinite(v))return false;
 detail::add_exact_product(p,n,-1,v);int d=sign(p,n);
 r.lower=d<0?std::nextafter(v,-INFINITY):v;r.upper=d>0?std::nextafter(v,INFINITY):v;
 return std::isfinite(r.lower)&&std::isfinite(r.upper);
}
bool quotient(RelaxationInterval a,RelaxationInterval b,RelaxationInterval&out){
 if(!(b.lower>0))return false;
 double l=a.lower/(a.lower>=0?b.upper:b.lower),h=a.upper/(a.upper>=0?b.lower:b.upper);
 if(!std::isfinite(l)||!std::isfinite(h))return false;
 out.lower=a.lower==0?0:std::nextafter(l,-INFINITY);
 out.upper=a.upper==0?0:std::nextafter(h,INFINITY);
 return std::isfinite(out.lower)&&std::isfinite(out.upper);
}
bool inverse_step(const KronResult&factor,std::span<const double>c,std::span<const double>w,const Components&co,std::vector<double>&out){
 std::vector<long double>rhs(c.size()),x(c.size()),maximum(co.count);
 for(std::size_t i=0;i<c.size();++i){rhs[i]=(long double)c[i]*w[i];if(!(rhs[i]>0)||!std::isfinite(rhs[i]))return false;}
 for(const auto&step:factor.reverse_recipe){
  auto q=rhs[step.node];x[step.node]=q/step.pivot;if(!(x[step.node]>0)||!std::isfinite(x[step.node]))return false;
  for(auto[j,a]:step.weights){rhs[j]+=a*q;if(!std::isfinite(rhs[j]))return false;}
 }
 for(auto it=factor.reverse_recipe.rbegin();it!=factor.reverse_recipe.rend();++it){
  auto&v=x[it->node];for(auto[j,a]:it->weights)v+=a*x[j];
  if(!(v>0)||!std::isfinite(v))return false;
  maximum[co.ids[it->node]]=std::max(maximum[co.ids[it->node]],v);
 }
 out.resize(c.size());
 for(std::size_t i=0;i<c.size();++i){out[i]=(double)(x[i]/maximum[co.ids[i]]);if(!(out[i]>0)||!std::isfinite(out[i]))return false;}
 return true;
}
}
GraphRelaxationWitness certify_graph_relaxation_rate(std::span<const double>c,std::span<const double>s,std::span<const PassiveGraphLink>e,
 std::span<const double>w,std::size_t budget){
 validate(c,s,e);auto n=c.size();if(w.size()!=n)throw std::invalid_argument("invalid relaxation witness size");
 for(double x:w)if(!std::isfinite(x)||x<=0)throw std::invalid_argument("invalid relaxation witness");
 GraphRelaxationWitness r;
 if(!spend(r.work,budget,n)||!spend(r.work,budget,e.size())||!spend(r.work,budget,e.size())){r.status=GraphRelaxationStatus::WorkBudget;return r;}
 auto co=components(s,e);if(!co.grounded){r.status=GraphRelaxationStatus::Ungrounded;return r;}
 std::vector<std::vector<std::size_t>>adj(n);for(std::size_t k=0;k<e.size();++k){adj[e[k].a].push_back(k);adj[e[k].b].push_back(k);}
 std::vector<RelaxationInterval>ci(co.count,{INFINITY,-INFINITY});
 try{
 for(std::size_t i=0;i<n;++i){
  Acc p{},m{},dp{},dm{};detail::add_exact_product(p,m,s[i],w[i]);detail::add_exact_product(dp,dm,c[i],w[i]);
  for(auto k:adj[i]){auto a=e[k];auto j=a.a==i?a.b:a.a;detail::add_exact_product(p,m,a.conductance,w[i]);detail::add_exact_product(p,m,-a.conductance,w[j]);}
  RelaxationInterval ni,di,v;if(!outward(p,m,ni)||!outward(dp,dm,di)||!quotient(ni,di,v))return r;
  auto& z=ci[co.ids[i]];z.lower=std::min(z.lower,v.lower);z.upper=std::max(z.upper,v.upper);
 }
 }catch(const std::overflow_error&){return r;}
 RelaxationInterval global{INFINITY,INFINITY};
 for(auto&v:ci){v.lower=std::max(0.,v.lower);global.lower=std::min(global.lower,v.lower);global.upper=std::min(global.upper,v.upper);}
 if(!(global.upper>0)||global.lower>global.upper)return r;
 r.components=std::move(ci);r.rate=global;r.positive_weights.assign(w.begin(),w.end());r.status=GraphRelaxationStatus::Certified;return r;
}
GraphRelaxationResult enclose_graph_relaxation_rate(std::span<const double>c,std::span<const double>s,std::span<const PassiveGraphLink>e,
 const GraphRelaxationOptions&o){
 validate(c,s,e);if(!std::isfinite(o.relative_width_tolerance)||o.relative_width_tolerance<0)throw std::invalid_argument("invalid relaxation tolerance");
 GraphRelaxationResult r;auto co=components(s,e);r.components=co.count;
 if(!co.grounded){r.status=GraphRelaxationStatus::Ungrounded;return r;}
 if(o.maximum_iterations==0){r.status=GraphRelaxationStatus::WorkBudget;return r;}
 auto n=c.size();std::vector<double>w(n,1);
 auto factor=reduce_passive_graph(s,e,std::vector<double>(n),{},o.factor);r.factor_work=factor.work;
 if(factor.status!=KronStatus::Reduced){r.status=factor.status==KronStatus::WorkBudget?GraphRelaxationStatus::WorkBudget:GraphRelaxationStatus::FactorUnavailable;return r;}
 RelaxationInterval best{0,INFINITY};GraphRelaxationStatus stop=GraphRelaxationStatus::WideCertified;
 for(std::size_t k=0;k<o.maximum_iterations;++k){
  auto v=certify_graph_relaxation_rate(c,s,e,w,o.maximum_work-r.work);r.work+=v.work;
  if(v.status!=GraphRelaxationStatus::Certified){stop=v.status;break;}
  best.lower=std::max(best.lower,v.rate.lower);best.upper=std::min(best.upper,v.rate.upper);r.history.push_back(std::move(v));
  if(best.lower>best.upper){r.status=GraphRelaxationStatus::ArithmeticRange;r.history.clear();return r;}
  if(best.lower>0&&((long double)best.upper-best.lower)/best.upper<=o.relative_width_tolerance){stop=GraphRelaxationStatus::Certified;break;}
  if(k+1==o.maximum_iterations)break;
  bool budget=true;for(const auto&step:factor.reverse_recipe){
   if(!spend(r.work,o.maximum_work,1)||!spend(r.work,o.maximum_work,step.weights.size())||!spend(r.work,o.maximum_work,step.weights.size())){budget=false;break;}
  }
  if(!budget){stop=GraphRelaxationStatus::WorkBudget;break;}
  std::vector<double>x;if(!inverse_step(factor,c,w,co,x)){stop=GraphRelaxationStatus::ArithmeticRange;break;}
  if(x==w)break;
  w=std::move(x);
 }
 if(!(best.lower>0)||!std::isfinite(best.upper)){r.status=stop==GraphRelaxationStatus::WideCertified?GraphRelaxationStatus::ArithmeticRange:stop;return r;}
 RelaxationInterval tau;if(!quotient({1,1},best,tau)){r.status=GraphRelaxationStatus::ArithmeticRange;return r;}
 r.rate=best;r.time_constant=tau;r.status=stop==GraphRelaxationStatus::Certified?stop:GraphRelaxationStatus::WideCertified;return r;
}
}
