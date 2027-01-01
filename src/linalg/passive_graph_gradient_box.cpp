#include "toxal/linalg/passive_graph_gradient_box.hpp"
#include "csr_exact_dot.hpp"
#include <cmath>
#include <cfenv>
#include <algorithm>
#include <stdexcept>
#include <limits>
namespace toxal::linalg {
namespace {
using Acc=detail::ExactAccumulator;
int sign(const Acc&a,const Acc&b){auto k=detail::differing_limb_end(a,b);return k==0?0:(a[k-1]>b[k-1]?1:-1);}
bool round_out(Acc p,Acc n,GraphBoxInterval&out){
 double v=detail::round_exact_difference(p,n);
 if(!std::isfinite(v))return false;
 detail::add_exact_product(p,n,-1,v);
 int d=sign(p,n);
 out.low=d<0?std::nextafter(v,-INFINITY):v;out.high=d>0?std::nextafter(v,INFINITY):v;
 return std::isfinite(out.low)&&std::isfinite(out.high);
}
bool exact_difference(double a,double b,GraphBoxInterval&out){
 Acc p{},n{};detail::add_exact_product(p,n,a,1);detail::add_exact_product(p,n,-b,1);return round_out(p,n,out);
}
bool diff(GraphBoxInterval a,GraphBoxInterval b,GraphBoxInterval&out){
 GraphBoxInterval l,h;if(!exact_difference(a.low,b.high,l)||!exact_difference(a.high,b.low,h))return false;
 out={l.low,h.high};return true;
}
bool product(GraphBoxInterval a,GraphBoxInterval b,GraphBoxInterval&out){
 out={INFINITY,-INFINITY};
 for(double x:{a.low,a.high})for(double y:{b.low,b.high}){
  Acc p{},n{};detail::add_exact_product(p,n,x,y);GraphBoxInterval v;if(!round_out(p,n,v))return false;
  out.low=std::min(out.low,v.low);out.high=std::max(out.high,v.high);}
 return true;
}
std::vector<ThresholdSinkBox> linear(std::span<const GraphBoxInterval>s){
 std::vector<ThresholdSinkBox> out;for(auto a:s)out.push_back({a,{0,0},{0,0}});return out;
}
std::vector<GraphBoxInterval>point(std::span<const double>c){
 std::vector<GraphBoxInterval>out;for(double a:c){if(!std::isfinite(a))throw std::invalid_argument("invalid graph box functional");out.push_back({a,a});}return out;
}
}
GraphGradientBoxResult certify_passive_graph_gradient_box(std::span<const GraphBoxInterval>s,std::span<const GraphBoxLink>e,std::span<const GraphBoxInterval>q,
 std::span<const double>c,std::span<const double>xl,std::span<const double>xu,std::span<const double>yl,std::span<const double>yu,std::size_t budget){
 if(std::fegetround()!=FE_TONEAREST)throw std::invalid_argument("gradient box requires nearest rounding");
 if(c.size()!=s.size())throw std::invalid_argument("invalid gradient functional dimension");
 GraphGradientBoxResult r;auto sink=linear(s);auto dual=point(c);
 auto p=verify_nonlinear_graph_box(sink,e,q,xl,xu,budget);r.verification_work=p.outer_verification_work;
 if(p.status!=NonlinearBoxStatus::Certified){r.status=p.status==NonlinearBoxStatus::WorkBudget?GradientBoxStatus::WorkBudget:GradientBoxStatus::PrimalUnavailable;return r;}
 auto d=verify_nonlinear_graph_box(sink,e,dual,yl,yu,budget-r.verification_work);r.verification_work+=d.outer_verification_work;
 if(d.status!=NonlinearBoxStatus::Certified){r.status=d.status==NonlinearBoxStatus::WorkBudget?GradientBoxStatus::WorkBudget:GradientBoxStatus::DualUnavailable;return r;}
 auto fail=[&](){GraphGradientBoxResult z;z.status=GradientBoxStatus::ArithmeticRange;z.verification_work=r.verification_work;return z;};
 auto n=s.size();
 try{
 r.edge_derivative.resize(e.size());r.sink_derivative.resize(n);r.source_derivative.resize(n);
 Acc lp{},ln{},hp{},hn{};
 for(std::size_t i=0;i<n;++i){
  GraphBoxInterval x{xl[i],xu[i]},y{yl[i],yu[i]},z;
  if(!product(x,y,z))return fail();
  r.sink_derivative[i]={-z.high,-z.low};r.source_derivative[i]=y;
  detail::add_exact_product(lp,ln,c[i],c[i]>=0?xl[i]:xu[i]);detail::add_exact_product(hp,hn,c[i],c[i]>=0?xu[i]:xl[i]);
 }
 GraphBoxInterval a,b;if(!round_out(lp,ln,a)||!round_out(hp,hn,b))return fail();r.objective={a.low,b.high};
 for(std::size_t k=0;k<e.size();++k){
  auto l=e[k];GraphBoxInterval dx,dy,z;
  if(!diff({xl[l.a],xu[l.a]},{xl[l.b],xu[l.b]},dx)||!diff({yl[l.a],yu[l.a]},{yl[l.b],yu[l.b]},dy)||!product(dx,dy,z))return fail();
  r.edge_derivative[k]={-z.high,-z.low};
 }
 }catch(const std::overflow_error&){return fail();}
 r.primal_lower.assign(xl.begin(),xl.end());r.primal_upper.assign(xu.begin(),xu.end());
 r.adjoint_lower.assign(yl.begin(),yl.end());r.adjoint_upper.assign(yu.begin(),yu.end());r.status=GradientBoxStatus::Certified;return r;
}
GraphGradientBoxResult enclose_passive_graph_gradient_box(std::span<const GraphBoxInterval>s,std::span<const GraphBoxLink>e,std::span<const GraphBoxInterval>q,
 std::span<const double>c,const GraphGradientBoxOptions&o){
 if(c.size()!=s.size())throw std::invalid_argument("invalid gradient functional dimension");
 if(std::fegetround()!=FE_TONEAREST)throw std::invalid_argument("gradient box requires nearest rounding");
 auto sink=linear(s);auto dual=point(c);
 GraphGradientBoxResult r;auto x=tighten_nonlinear_graph_box(sink,e,q,o.solve);r.primal_row_checks=x.row_checks;r.primal_rescued=x.rescued;
 if(x.status!=NonlinearTighteningStatus::Certified){r.status=x.status==NonlinearTighteningStatus::WorkBudget?GradientBoxStatus::WorkBudget:GradientBoxStatus::PrimalUnavailable;return r;}
 auto y=tighten_nonlinear_graph_box(sink,e,dual,o.solve);r.adjoint_row_checks=y.row_checks;r.adjoint_rescued=y.rescued;
 if(y.status!=NonlinearTighteningStatus::Certified){r.status=y.status==NonlinearTighteningStatus::WorkBudget?GradientBoxStatus::WorkBudget:GradientBoxStatus::DualUnavailable;return r;}
 r=certify_passive_graph_gradient_box(s,e,q,c,x.lower,x.upper,y.lower,y.upper,o.maximum_verification_work);
 r.primal_row_checks=x.row_checks;r.adjoint_row_checks=y.row_checks;r.primal_rescued=x.rescued;r.adjoint_rescued=y.rescued;return r;
}
}
