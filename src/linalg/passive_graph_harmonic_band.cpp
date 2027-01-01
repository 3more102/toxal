#include "toxal/linalg/passive_graph_harmonic_band.hpp"
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
namespace toxal::linalg {namespace {
struct Range{};
constexpr double inf=std::numeric_limits<double>::infinity();
double up(double x){if(!std::isfinite(x))throw Range{};double y=std::nextafter(x,inf);if(!std::isfinite(y))throw Range{};return y;}
double dn(double x){if(!std::isfinite(x))throw Range{};double y=std::nextafter(x,-inf);if(!std::isfinite(y))throw Range{};return y;}
double plus(double a,double b){return a==0?b:b==0?a:up(a+b);}
double prod(double a,double b){return a==0||b==0?0:up(a*b);}
double rootup(double a){return a==0?0:up(std::sqrt(a));}
double rootdn(double a){return a==0?0:std::max(0.,dn(std::sqrt(a)));}
double divideup(double a,double b){if(!(b>0))throw Range{};return a==0?0:up(a/b);}
RelaxationInterval abs_interval(std::complex<double>x){
 double a=std::abs(x.real()),b=std::abs(x.imag());double hi=rootup(plus(prod(a,a),prod(b,b)));
 double al=a==0?0:std::max(0.,dn(a*a)),bl=b==0?0:std::max(0.,dn(b*b));
 double lo=rootdn(al==0?bl:bl==0?al:std::max(0.,dn(al+bl)));return {lo,hi};
}
RelaxationInterval expand(RelaxationInterval a,double e){return {e==0?a.lower:std::max(0.,dn(a.lower-e)),plus(a.upper,e)};}
void add_counter(std::size_t& x,std::size_t y){if(y>std::numeric_limits<std::size_t>::max()-x)throw Range{};x+=y;}
GraphHarmonicBandCell evaluate(std::span<const double>c,std::span<const double>s,std::span<const PassiveGraphLink>e,std::span<const std::complex<double>>f,double lo,double hi,std::size_t depth,const GraphHarmonicBandOptions&o,GraphHarmonicBandResult&r){
 GraphHarmonicBandCell z;z.frequency_lower=lo;z.frequency_upper=hi;z.center=std::midpoint(lo,hi);z.depth=depth;
 z.center_solution=solve_graph_harmonic(c,s,e,f,z.center,o.solver);add_counter(r.solves,1);add_counter(r.solver_work,z.center_solution.work);add_counter(r.relaxation_work,z.center_solution.relaxation_work);add_counter(r.factor_work,z.center_solution.factor_work);
 if(z.center_solution.status!=GraphHarmonicStatus::Certified)return z;
 // Fixed-center residual extends to every frequency: r(w)=r(w0)-i(w-w0)C z0.
 // ||C^-1/2 r(w)|| <= center residual upper + |dw| ||C^1/2 z0||.
 try{
  z.singular_value_lower=std::max(lo,z.center_solution.spectral_rate_lower);if(!(z.singular_value_lower>0))return z;
  double squared=0;std::vector<RelaxationInterval> a(c.size());
  for(std::size_t i=0;i<c.size();++i){a[i]=abs_interval(z.center_solution.field[i]);squared=plus(squared,prod(c[i],prod(a[i].upper,a[i].upper)));}
  double d=std::max(z.center-lo,hi-z.center);if(d!=0)d=up(d);
  double residual=plus(z.center_solution.residual_weighted_upper,prod(d,rootup(squared)));
  z.weighted_error_upper=divideup(residual,z.singular_value_lower);
  std::vector<RelaxationInterval>b(c.size()),m(c.size());for(std::size_t i=0;i<c.size();++i){double err=divideup(z.weighted_error_upper,rootdn(c[i]));b[i]=expand(a[i],err);m[i]=expand(a[i],z.center_solution.component_error_upper[i]);}
  z.magnitudes=std::move(b);z.center_magnitudes=std::move(m);z.certified=true;
 }catch(Range&){}return z;
}
double score(GraphHarmonicBandCell const& c,GraphHarmonicBandOptions const&o){
 if(!c.certified)return inf;
 double q=0;for(auto b:c.magnitudes){double w=b.upper-b.lower;double t=std::max(o.absolute_tolerance,o.relative_tolerance*b.upper);q=std::max(q,t>0?w/t:(w==0?0:inf));}return q;
}
}
GraphHarmonicBandResult enclose_graph_harmonic_band(std::span<const double>c,std::span<const double>s,std::span<const PassiveGraphLink>e,std::span<const std::complex<double>>f,double lo,double hi,const GraphHarmonicBandOptions&o){
 if(c.empty()||s.size()!=c.size()||f.size()!=c.size()||!std::isfinite(lo)||!std::isfinite(hi)||lo<0||hi<lo||!std::isfinite(o.absolute_tolerance)||o.absolute_tolerance<0||!std::isfinite(o.relative_tolerance)||o.relative_tolerance<0)throw std::invalid_argument("harmonic band input");
 GraphHarmonicBandResult r;if(std::fegetround()!=FE_TONEAREST)return r;if(o.maximum_cells==0){r.status=GraphHarmonicBandStatus::WorkBudget;return r;}
 try{
  r.cover.push_back(evaluate(c,s,e,f,lo,hi,0,o,r));
  while(r.cover.size()<o.maximum_cells){
   std::size_t best=r.cover.size();double q=1;
   for(std::size_t i=0;i<r.cover.size();++i){auto const& z=r.cover[i];double t=score(z,o);if(z.depth<o.maximum_depth&&z.center>z.frequency_lower&&z.center<z.frequency_upper&&t>q){q=t;best=i;}}
   if(best==r.cover.size())break;
   auto z=r.cover[best];auto a=evaluate(c,s,e,f,z.frequency_lower,z.center,z.depth+1,o,r);auto b=evaluate(c,s,e,f,z.center,z.frequency_upper,z.depth+1,o,r);
   r.cover[best]=std::move(a);r.cover.insert(r.cover.begin()+static_cast<std::ptrdiff_t>(best+1),std::move(b));
  }
 }catch(Range&){return r;}
 bool all=true,target=true;for(auto const&z:r.cover){all=all&&z.certified;target=target&&score(z,o)<=1;}
 if(!all){r.status=r.cover.size()>=o.maximum_cells?GraphHarmonicBandStatus::WorkBudget:GraphHarmonicBandStatus::Uncertified;return r;}
 r.minimum_magnitude.assign(c.size(),{inf,inf});r.maximum_magnitude.assign(c.size(),{0,0});
 for(auto const&z:r.cover)for(std::size_t i=0;i<c.size();++i){auto b=z.magnitudes[i],m=z.center_magnitudes[i];auto& mn=r.minimum_magnitude[i];auto&mx=r.maximum_magnitude[i];mn.lower=std::min(mn.lower,b.lower);mn.upper=std::min(mn.upper,m.upper);mx.lower=std::max(mx.lower,m.lower);mx.upper=std::max(mx.upper,b.upper);}
 r.status=target?GraphHarmonicBandStatus::Certified:GraphHarmonicBandStatus::WideCertified;return r;
}
}
