#include "toxal/linalg/driven_graph_uniformization.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <utility>
namespace toxal::linalg {
DrivenGraphTransientResult propagate_driven_passive_graph(std::span<const double> c,
 std::span<const double> sink,std::span<const PassiveGraphLink> links,std::span<const double> initial,
 std::span<const double> source,double time,const PassiveGraphOptions& o){
 using W=long double;DrivenGraphTransientResult r;
 const auto n=c.size();
 if(!n||n>200000||sink.size()!=n||initial.size()!=n||source.size()!=n||links.size()>2000000||
 !std::isfinite(time)||time<0||!(o.truncation_relative_tolerance>0&&o.truncation_relative_tolerance<1)||
 !o.maximum_slices||o.maximum_slices>100000||!o.maximum_terms_per_slice||o.maximum_terms_per_slice>4096||!o.maximum_operator_work)
 throw std::invalid_argument("Invalid driven passive graph inputs or work bounds");
 std::vector<W> rate(n),diag(n),q(n),u(n),v(n),next(n),sum(n);
 std::vector<std::vector<std::pair<std::size_t,W>>> adj(n);
 W B=0,Q=0,S=0,energy0=0,power=0;
 for(std::size_t i=0;i<n;++i){
  if(!(c[i]>0)||!std::isfinite(c[i])||!std::isfinite(sink[i])||sink[i]<0||
  !std::isfinite(initial[i])||!std::isfinite(source[i]))throw std::invalid_argument("Invalid driven graph data");
  rate[i]=W(sink[i])/c[i];q[i]=W(source[i])/c[i];u[i]=initial[i];
  if(!std::isfinite(rate[i])||!std::isfinite(q[i])||(sink[i]>0&&rate[i]==0)||(source[i]!=0&&q[i]==0))return r;
  B=std::max(B,std::abs(u[i]));Q=std::max(Q,std::abs(q[i]));S+=sink[i];energy0+=W(c[i])*u[i];power+=source[i];
 }
 std::set<std::pair<std::size_t,std::size_t>> seen;
 for(auto e:links){
  if(e.a>=n||e.b>=n||e.a==e.b||!(e.conductance>0)||!std::isfinite(e.conductance)||
   !seen.insert(std::minmax(e.a,e.b)).second)throw std::invalid_argument("Invalid or duplicate driven graph link");
  W a=W(e.conductance)/c[e.a],b=W(e.conductance)/c[e.b];
  if(!(a>0&&b>0)||!std::isfinite(a)||!std::isfinite(b))return r;
  adj[e.a].push_back({e.b,a});adj[e.b].push_back({e.a,b});rate[e.a]+=a;rate[e.b]+=b;
 }
 const W injected=power*W(time); W lambda=*std::max_element(rate.begin(),rate.end());
 auto finish=[&](W sink_e,W error,W sink_error){
  W e1=0;std::vector<double> field;field.reserve(n);
  for(std::size_t i=0;i<n;++i){double v0=static_cast<double>(u[i]);if(!std::isfinite(v0))return false;field.push_back(v0);e1+=W(c[i])*v0;}
  auto outward=[](W x){double z=static_cast<double>(x);return x==0?0.:std::nextafter(z,std::numeric_limits<double>::infinity());};
  r.weighted_energy_initial=static_cast<double>(energy0);r.weighted_energy_final=static_cast<double>(e1);
  r.injected_energy=static_cast<double>(injected);r.sink_energy=static_cast<double>(sink_e);
  r.balance_defect=static_cast<double>(energy0+injected-sink_e-e1);
  r.temperature_truncation_estimate=outward(error);r.sink_energy_truncation_estimate=outward(sink_error);
  for(double z:{r.weighted_energy_initial,r.weighted_energy_final,r.injected_energy,r.sink_energy,r.balance_defect,r.temperature_truncation_estimate,r.sink_energy_truncation_estimate})
   if(!std::isfinite(z))return false;
  r.field=std::move(field);r.status=PassiveGraphStatus::Converged;return true;
 };
 if(time==0||lambda==0){if(time>0)for(std::size_t i=0;i<n;++i)u[i]+=W(time)*q[i];finish(0,0,0);return r;}
 if(!std::isfinite(lambda))return r;
 lambda=std::nextafter(lambda,std::numeric_limits<W>::infinity());
 const W mu_total=lambda*W(time);if(!std::isfinite(mu_total)||mu_total==0)return r;
 const W ns=std::ceil(mu_total/16.L);if(ns>W(o.maximum_slices)){r.status=PassiveGraphStatus::SliceBudget;return r;}
 r.slices=std::max<std::size_t>(1,static_cast<std::size_t>(ns));
 const W mu=mu_total/W(r.slices),dt=W(time)/r.slices;
 const W global_scale=B+W(time)*Q; if(!std::isfinite(global_scale))return r;
 if(global_scale==0){finish(0,0,0);return r;}
 const W target=W(o.truncation_relative_tolerance)/r.slices*global_scale;
 const W Qstep=Q/lambda,Sstep=S/lambda;
 if(!(target>0)||!std::isfinite(target)||!std::isfinite(Qstep)||!std::isfinite(Sstep))return r;
 for(std::size_t i=0;i<n;++i){
  diag[i]=1-rate[i]/lambda;if(diag[i]<0)return r;
  for(auto& a:adj[i])a.second/=lambda;
  std::sort(adj[i].begin(),adj[i].end());
  q[i]/=lambda;if(!std::isfinite(q[i]))return r;
 }
 W temp_error=0,sink_error=0,sink_total=0;std::size_t work=0;const auto step_work=2*n+2*links.size();
 for(std::size_t slice=0;slice<r.slices;++slice){
  W b0=0;for(W x:u)b0=std::max(b0,std::abs(x));
  v=u; W prob=std::exp(-mu),z=0,zsum=0;
  for(std::size_t i=0;i<n;++i)sum[i]=prob*v[i];
  std::size_t k=0;W tail_temp=0,tail_sink=0;
  for(;;){
   const W omitted=prob*mu/W(k+1),ratio=mu/W(k+2);
   if(ratio<1){
    const W d=1-ratio,first=W(k+1);
    // Geometric majorants of omitted p_j, j*p_j and j^2*p_j.
    const W t0=omitted/d,t1=omitted*(first/d+ratio/(d*d));
    const W t2=omitted*(first*first/d+2*first*ratio/(d*d)+ratio*(1+ratio)/(d*d*d));
    tail_temp=b0*t0+Qstep*t1;
    tail_sink=Sstep*(b0*t1+Qstep*t2/2);
    // Control the temperature tail and also the sink tail against a
    // dimensionally consistent scale (zero S needs no sink tail).
    const W sink_target=target*dt*S;
    if(std::isfinite(tail_temp)&&std::isfinite(tail_sink)&&tail_temp<=target&&
      (S==0||(std::isfinite(sink_target)&&tail_sink<=sink_target)))break;
   }
   if(k+1>=o.maximum_terms_per_slice){r.status=PassiveGraphStatus::TermBudget;return r;}
   if(step_work>o.maximum_operator_work-work){r.status=PassiveGraphStatus::WorkBudget;return r;}
   work+=step_work;++k;prob=omitted;
   W sink_increment=0;for(std::size_t i=0;i<n;++i)sink_increment+=W(sink[i])*v[i]/lambda;
   z+=sink_increment;
   for(std::size_t i=0;i<n;++i){W a=diag[i]*v[i]+q[i];for(auto [j,w]:adj[i])a+=w*v[j];next[i]=a;}
   v.swap(next);for(std::size_t i=0;i<n;++i)sum[i]+=prob*v[i];
   zsum+=prob*z;
  }
  r.terms+=k+1;sink_error+=tail_sink+dt*S*temp_error;temp_error+=tail_temp;sink_total+=zsum;u.swap(sum);
  if(!std::isfinite(temp_error)||!std::isfinite(sink_error)||!std::isfinite(sink_total))return r;
 }
 finish(sink_total,temp_error,sink_error);return r;
}
}
