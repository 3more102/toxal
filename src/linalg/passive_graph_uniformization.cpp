#include "toxal/linalg/passive_graph_uniformization.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <utility>
namespace toxal::linalg {
PassiveGraphTransientResult propagate_passive_graph(std::span<const double> c,
 std::span<const double> sink,std::span<const PassiveGraphLink> links,
 std::span<const double> x,double time,const PassiveGraphOptions& o){
 using W=long double; PassiveGraphTransientResult r;
 const auto n=c.size();
 if(!n||n>200000||sink.size()!=n||x.size()!=n||links.size()>2000000||
 !std::isfinite(time)||time<0||!(o.truncation_relative_tolerance>0&&o.truncation_relative_tolerance<1)||
 !o.maximum_slices||o.maximum_slices>100000||!o.maximum_terms_per_slice||o.maximum_terms_per_slice>4096||!o.maximum_operator_work)
 throw std::invalid_argument("Invalid passive graph inputs or work limits");
 std::vector<W> rate(n),diag(n),u(n),next(n),sum(n),p(n);
 std::vector<std::vector<std::pair<std::size_t,W>>> adj(n);
 W bound=0,initial_energy=0;
 for(std::size_t i=0;i<n;++i){
  if(!(c[i]>0)||!std::isfinite(c[i])||!std::isfinite(sink[i])||sink[i]<0||!std::isfinite(x[i]))
   throw std::invalid_argument("Invalid passive graph capacity, sink, or initial state");
  rate[i]=W(sink[i])/c[i];if(!std::isfinite(rate[i])||(sink[i]>0&&rate[i]==0))return r;u[i]=x[i];bound=std::max(bound,std::abs(u[i]));
  initial_energy+=W(c[i])*u[i];
 }
 std::set<std::pair<std::size_t,std::size_t>> seen;
 for(auto e:links){
  if(e.a>=n||e.b>=n||e.a==e.b||!(e.conductance>0)||!std::isfinite(e.conductance)||
   !seen.insert(std::minmax(e.a,e.b)).second)throw std::invalid_argument("Invalid or duplicate passive graph link");
  W a=W(e.conductance)/c[e.a],b=W(e.conductance)/c[e.b];
  if(!(a>0&&b>0)||!std::isfinite(a)||!std::isfinite(b))return r;
  adj[e.a].push_back({e.b,a});adj[e.b].push_back({e.a,b});rate[e.a]+=a;rate[e.b]+=b;
 }
 auto lambda=*std::max_element(rate.begin(),rate.end());
 auto finish=[&](W err){
  W energy=0;std::vector<double> out;out.reserve(n);
  for(std::size_t i=0;i<n;++i){double v=static_cast<double>(u[i]);if(!std::isfinite(v))return false;out.push_back(v);energy+=W(c[i])*v;}
  double ei=static_cast<double>(initial_energy),ef=static_cast<double>(energy),er=static_cast<double>(err);
  if(!std::isfinite(ei)||!std::isfinite(ef)||!std::isfinite(er))return false;
  r.field=std::move(out);r.weighted_energy_initial=ei;r.weighted_energy_final=ef;
  r.truncation_bound=er==0?(err>0?std::numeric_limits<double>::denorm_min():0):std::nextafter(er,std::numeric_limits<double>::infinity());
  if(!std::isfinite(r.truncation_bound)){r.field.clear();return false;}
  r.status=PassiveGraphStatus::Converged;return true;};
 if(lambda==0||time==0||bound==0){finish(0);return r;}
 if(!std::isfinite(lambda))return r;
 lambda=std::nextafter(lambda,std::numeric_limits<W>::infinity());
 W mu_total=lambda*W(time);
 if(!std::isfinite(mu_total)||mu_total==0)return r;
 W ns=std::ceil(mu_total/16.L);
 if(ns>W(o.maximum_slices)){r.status=PassiveGraphStatus::SliceBudget;return r;}
 r.slices=std::max<std::size_t>(1,static_cast<std::size_t>(ns));
 const W mu=mu_total/W(r.slices);
 for(std::size_t i=0;i<n;++i){diag[i]=1-rate[i]/lambda;if(diag[i]<0)return r;
  for(auto& a:adj[i])a.second/=lambda;
  std::sort(adj[i].begin(),adj[i].end());
 }
 W accumulated_tail=0;std::size_t work=0;const auto step_work=n+2*links.size();
 const W per=W(o.truncation_relative_tolerance)/W(r.slices);
 for(std::size_t s=0;s<r.slices;++s){
  p=u;W prob=std::exp(-mu);for(std::size_t i=0;i<n;++i)sum[i]=prob*p[i];
  std::size_t k=0;W tail=1;
  for(;;){
   const W omitted=prob*mu/W(k+1),ratio=mu/W(k+2);
   if(ratio<1){tail=omitted/(1-ratio);if(tail<=per)break;}
   if(k+1>=o.maximum_terms_per_slice){r.status=PassiveGraphStatus::TermBudget;return r;}
   if(step_work>o.maximum_operator_work-work){r.status=PassiveGraphStatus::WorkBudget;return r;}
   work+=step_work;++k;prob=omitted;
   for(std::size_t i=0;i<n;++i){W v=diag[i]*p[i];for(auto [j,a]:adj[i])v+=a*p[j];next[i]=v;}
   p.swap(next);for(std::size_t i=0;i<n;++i)sum[i]+=prob*p[i];
  }
  r.terms+=k+1;accumulated_tail+=tail;u.swap(sum);
 }
 finish(accumulated_tail*bound);return r;
}
}
