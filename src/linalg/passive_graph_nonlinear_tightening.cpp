#include "toxal/linalg/passive_graph_nonlinear_tightening.hpp"
#include "csr_exact_dot.hpp"
#include <algorithm>
#include <numeric>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace toxal::linalg {
namespace {
double select(GraphBoxInterval a,double x,double y,bool min){return (x>=y)==min?a.low:a.high;}
using Acc=detail::ExactAccumulator;
int sign(const Acc&a,const Acc&b){auto k=detail::differing_limb_end(a,b);return k==0?0:(a[k-1]>b[k-1]?1:-1);}
struct Row {ThresholdSinkBox sink;GraphBoxInterval source;std::vector<std::pair<std::size_t,GraphBoxInterval>>neighbors;};
bool exact_row(const Row&r,std::span<const double>x,std::size_t i,bool lower){
 Acc p{},n{};double v=x[i];bool min=!lower;auto h=min?r.sink.activated.low:r.sink.activated.high,t=min?r.sink.threshold.high:r.sink.threshold.low;
 detail::add_exact_product(p,n,select(r.sink.baseline,v,0,min),v);
 detail::add_exact_product(p,n,-1,min?r.source.high:r.source.low);
 if(v>t){detail::add_exact_product(p,n,h,v);detail::add_exact_product(p,n,-h,t);}
 for(auto [j,g]:r.neighbors){auto a=select(g,v,x[j],min);detail::add_exact_product(p,n,a,v);detail::add_exact_product(p,n,-a,x[j]);}
 return lower?sign(p,n)<=0:sign(p,n)>=0;
}
// Numerical local scalar root for a monotone piecewise affine worst row.
// Its use is only as a proposal; exact row/certificate gates are independent.
bool local_root(const Row&r,std::span<const double>x,bool min,long double margin,double&result){
 auto s=r.sink.baseline;double h=min?r.sink.activated.low:r.sink.activated.high,t=min?r.sink.threshold.high:r.sink.threshold.low;
 long double q=(min?r.source.high:r.source.low)+(min?margin:-margin);
 std::vector<double>b{0,t};for(auto [j,g]:r.neighbors)b.push_back(x[j]);
 std::sort(b.begin(),b.end());b.erase(std::unique(b.begin(),b.end()),b.end());
 auto value=[&](double v){
  long double f=(long double)select(s,v,0,min)*v-q;
  if(v>t)f+=(long double)h*((long double)v-t);
  for(auto [j,g]:r.neighbors)f+=(long double)select(g,v,x[j],min)*((long double)v-x[j]);
  return f;
 };
 auto convert=[&](long double y){result=(double)y;return std::isfinite(y)&&std::isfinite(result);};
 long double fl=value(b.front()),fh=value(b.back());
 if(!std::isfinite(fl)||!std::isfinite(fh))return false;
 if(fl>=0){long double slope=min?s.high:s.low;for(auto [j,g]:r.neighbors)slope+=min?g.high:g.low;
  if(!(slope>0))return false;
  return convert((long double)b.front()-fl/slope);}
 if(fh<=0){long double slope=(min?s.low:s.high)+(long double)h;for(auto[j,g]:r.neighbors)slope+=min?g.low:g.high;
  if(!(slope>0))return false;
  return convert((long double)b.back()-fh/slope);}
 for(std::size_t k=1;k<b.size();++k){
  auto v=value(b[k]);if(!std::isfinite(v))return false;
  if(v>=0){if(!(v>fl))return false;return convert((long double)b[k-1]+(-fl/(v-fl))*((long double)b[k]-b[k-1]));}
  fl=v;
 }
 return false;
}
}
NonlinearTighteningResult tighten_nonlinear_graph_box(std::span<const ThresholdSinkBox>s,std::span<const GraphBoxLink>e,
 std::span<const GraphBoxInterval>q,const NonlinearTighteningOptions&o){
 if(!std::isfinite(o.proposal_relative_margin)||o.proposal_relative_margin<=0)throw std::invalid_argument("invalid nonlinear proposal margin");
 NonlinearTighteningResult out;auto base=enclose_nonlinear_graph_box(s,e,q,o.initial);out.initial_status=base.status;
 if(base.status==NonlinearBoxStatus::Ungrounded||base.status==NonlinearBoxStatus::Unrepresentable)return out;
 auto n=s.size();
 std::vector<Row>rows(n);for(std::size_t i=0;i<n;++i){rows[i].sink=s[i];rows[i].source=q[i];}
 for(auto a:e){rows[a.a].neighbors.emplace_back(a.b,a.conductance);rows[a.b].neighbors.emplace_back(a.a,a.conductance);}
 auto verify=[&](std::span<const double>a,std::span<const double>b){
  auto r=verify_nonlinear_graph_box(s,e,q,a,b,o.maximum_certificate_work-out.certificate_work);out.certificate_work+=r.outer_verification_work;
  if(r.status==NonlinearBoxStatus::WorkBudget)out.reached_limit=true;
  return r.status;
 };
 if(base.status==NonlinearBoxStatus::Certified){out.initial_lower=std::move(base.lower);out.initial_upper=std::move(base.upper);}
 else{
  std::vector<double>lo(n),hi(n),a(n),b(n);
  long double scale=0;for(auto x:q)scale=std::max({scale,std::abs((long double)x.low),std::abs((long double)x.high)});
  long double margin=scale*o.proposal_relative_margin;if(margin==0)margin=std::numeric_limits<long double>::min();
  for(std::size_t k=0;k<o.maximum_proposal_sweeps;++k){
   ++out.proposal_sweeps;
   for(std::size_t i=0;i<n;++i){double v;
    if(!local_root(rows[i],lo,false,margin,v)){out.status=NonlinearTighteningStatus::Unrepresentable;return out;}lo[i]=v;
    if(!local_root(rows[i],hi,true,margin,v)){out.status=NonlinearTighteningStatus::Unrepresentable;return out;}hi[i]=v;}
   if(k%4!=3&&k+1!=o.maximum_proposal_sweeps)continue;
   for(std::size_t i=0;i<n;++i){a[i]=std::min(lo[i],hi[i]);b[i]=std::max(lo[i],hi[i]);}
   auto gate=verify(a,b);
   if(gate==NonlinearBoxStatus::Certified){out.initial_lower=a;out.initial_upper=b;out.rescued=true;break;}
   if(gate==NonlinearBoxStatus::WorkBudget){out.status=NonlinearTighteningStatus::WorkBudget;return out;}
  }
  if(out.initial_lower.empty()){out.reached_limit=true;return out;}
 }
 out.lower=out.initial_lower;out.upper=out.initial_upper;
 auto initial_result=[&](){out.lower=out.initial_lower;out.upper=out.initial_upper;out.proof.clear();out.status=NonlinearTighteningStatus::Certified;out.reached_limit=true;return out;};
 try{
 for(std::size_t sweep=0;sweep<o.maximum_tightening_sweeps;++sweep){
  ++out.tightening_sweeps;bool changed=false;
  for(std::size_t i=0;i<n;++i)for(bool lower:{true,false}){
   auto& x=lower?out.lower:out.upper;double a=out.lower[i],b=out.upper[i];
   for(std::size_t k=0;k<o.bisections_per_node;++k){
    double m=std::midpoint(a,b);if(!(a<m&&m<b))break;
    if(out.row_checks>=o.maximum_row_checks||out.proof.size()>=o.maximum_cuts){out.reached_limit=true;break;}
    double old=x[i];x[i]=m;++out.row_checks;
    if(exact_row(rows[i],x,i,lower)){
     out.proof.push_back({i,lower,m});changed=true;if(lower)a=m;else b=m;
    }else{x[i]=old;if(lower)b=m;else a=m;}
   }
   if(out.reached_limit)break;
  }
  if(out.reached_limit||!changed)break;
 }
 }catch(const std::overflow_error&){return initial_result();}
 auto final=verify(out.lower,out.upper);
 if(final!=NonlinearBoxStatus::Certified)return initial_result();
 out.status=NonlinearTighteningStatus::Certified;return out;
}
}
