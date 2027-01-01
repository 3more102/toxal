#include "toxal/linalg/passive_graph_harmonic.hpp"
#include "csr_exact_dot.hpp"
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace toxal::linalg {namespace {
using Z=std::complex<long double>;using Acc=detail::ExactAccumulator;
struct Range{};struct Budget{};struct I{double l{},h{};};
constexpr double inf=std::numeric_limits<double>::infinity();
double up(double v){if(!std::isfinite(v))throw Range{};v=std::nextafter(v,inf);if(!std::isfinite(v))throw Range{};return v;}
double down(double v){if(!std::isfinite(v))throw Range{};v=std::nextafter(v,-inf);if(!std::isfinite(v))throw Range{};return v;}
I exact_out(Acc p,Acc n){double v=detail::round_exact_difference(p,n);if(!std::isfinite(v))throw Range{};detail::add_exact_product(p,n,-1,v);auto k=detail::differing_limb_end(p,n);if(k==0)return {v,v};return p[k-1]>n[k-1]?I{v,up(v)}:I{down(v),v};}
I mul(I a,I b){if((a.l==0&&a.h==0)||(b.l==0&&b.h==0))return {};double t[]={a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h};return {down(*std::min_element(t,t+4)),up(*std::max_element(t,t+4))};}
I add(I a,I b){if(a.l==0&&a.h==0)return b;if(b.l==0&&b.h==0)return a;return {down(a.l+b.l),up(a.h+b.h)};}
double magnitude(I a){return std::max(std::abs(a.l),std::abs(a.h));}
// Norm components are combined with upward positive arithmetic. Avoid
// vendor hypot error assumptions: each basic square/add/sqrt is rounded out.
double add_square(double sum,double a){if(a==0)return sum;return up(sum+up(a*a));}
double sqrt_lower(double a){return a==0?0:std::max(0.,down(std::sqrt(a)));}
double sqrt_upper(double a){return a==0?0:up(std::sqrt(a));}
void spend(std::size_t& w,std::size_t cap,std::size_t k=1){if(k>cap-w)throw Budget{};w+=k;}
bool finite(Z z){return std::isfinite(z.real())&&std::isfinite(z.imag());}
}
GraphHarmonicResult solve_graph_harmonic(std::span<const double> c,std::span<const double>s,std::span<const PassiveGraphLink>e,std::span<const std::complex<double>>f,double omega,const GraphHarmonicOptions&o){
 auto n=c.size();if(n==0||s.size()!=n||f.size()!=n||!std::isfinite(omega))throw std::invalid_argument("harmonic graph dimensions/frequency");
 for(std::size_t i=0;i<n;++i)if(!std::isfinite(c[i])||c[i]<=0||!std::isfinite(s[i])||s[i]<0||!std::isfinite(f[i].real())||!std::isfinite(f[i].imag()))throw std::invalid_argument("harmonic graph input");
 for(auto l:e)if(l.a>=n||l.b>=n||l.a==l.b||!std::isfinite(l.conductance)||l.conductance<=0)throw std::invalid_argument("harmonic graph link");
 GraphHarmonicResult r;if(std::fegetround()!=FE_TONEAREST){r.status=GraphHarmonicStatus::ArithmeticRange;return r;}
 try{
 if(n>o.maximum_nodes||n>o.maximum_work/n)throw Budget{};
 spend(r.work,o.maximum_work,n*n);
 // Any certified positive weight gives a lower bound; an unavailable grounded
 // rate simply leaves the universal PSD lower bound zero.
 if(omega==0||std::abs(omega)<1){auto b=enclose_graph_relaxation_rate(c,s,e,o.relaxation);r.relaxation_work=b.work;r.factor_work=b.factor_work;if(b.status==GraphRelaxationStatus::Certified||b.status==GraphRelaxationStatus::WideCertified)r.spectral_rate_lower=b.rate.lower;}
 // ||(C^-1/2 L C^-1/2 + i omega I)^-1||_2 <= 1/max(lambda_lower,|omega|).
 // This weaker denominator avoids unsafe under/overflow in squaring disparate scales.
 r.singular_value_lower=std::max(r.spectral_rate_lower,std::abs(omega));if(!(r.singular_value_lower>0))return r;
 std::vector<Z>a(n*n),b(n);auto A=[&](std::size_t i,std::size_t j)->Z&{return a[i*n+j];};
 std::vector<std::vector<std::size_t>> adj(n);
 for(std::size_t i=0;i<n;++i){A(i,i)=Z(s[i],(long double)omega*c[i]);b[i]=Z(f[i].real(),f[i].imag());}
 for(std::size_t k=0;k<e.size();++k){auto l=e[k];spend(r.work,o.maximum_work);A(l.a,l.a)+=l.conductance;A(l.b,l.b)+=l.conductance;A(l.a,l.b)-=l.conductance;A(l.b,l.a)-=l.conductance;adj[l.a].push_back(k);adj[l.b].push_back(k);}
 for(std::size_t k=0;k<n;++k){std::size_t p=k;for(std::size_t i=k+1;i<n;++i){spend(r.work,o.maximum_work);if(std::abs(A(i,k))>std::abs(A(p,k)))p=i;}if(!finite(A(p,k))||std::abs(A(p,k))==0)throw Range{};
 if(p!=k){for(std::size_t j=k;j<n;++j)std::swap(A(p,j),A(k,j));std::swap(b[p],b[k]);}
 for(std::size_t i=k+1;i<n;++i){Z t=A(i,k)/A(k,k);if(!finite(t))throw Range{};for(std::size_t j=k+1;j<n;++j){spend(r.work,o.maximum_work);A(i,j)-=t*A(k,j);}b[i]-=t*b[k];}}
 std::vector<Z>x(n);std::vector<std::complex<double>> field(n);
 for(std::size_t k=n;k-->0;){Z v=b[k];for(std::size_t j=k+1;j<n;++j){spend(r.work,o.maximum_work);v-=A(k,j)*x[j];}x[k]=v/A(k,k);if(!finite(x[k]))throw Range{};field[k]={(double)x[k].real(),(double)x[k].imag()};if(!std::isfinite(field[k].real())||!std::isfinite(field[k].imag()))throw Range{};}
 double squared=0;std::vector<double> roots(n);
 // Linear edge terms and source residual are accumulated exactly; omega*C*x
 // uses an outward triple product because the exact accumulator is two-factor.
 for(std::size_t i=0;i<n;++i){spend(r.work,o.maximum_work);Acc pr{},nr{},pi{},ni{};auto v=field[i];detail::add_exact_product(pr,nr,f[i].real(),1);detail::add_exact_product(pi,ni,f[i].imag(),1);detail::add_exact_product(pr,nr,-s[i],v.real());detail::add_exact_product(pi,ni,-s[i],v.imag());
 for(auto k:adj[i]){spend(r.work,o.maximum_work);auto l=e[k];auto j=l.a==i?l.b:l.a;detail::add_exact_product(pr,nr,-l.conductance,v.real());detail::add_exact_product(pr,nr,l.conductance,field[j].real());detail::add_exact_product(pi,ni,-l.conductance,v.imag());detail::add_exact_product(pi,ni,l.conductance,field[j].imag());}
 I w=mul({omega,omega},{c[i],c[i]});I rr=add(exact_out(pr,nr),mul(w,{v.imag(),v.imag()}));I ri=add(exact_out(pi,ni),mul(w,{-v.real(),-v.real()}));roots[i]=sqrt_lower(c[i]);if(!(roots[i]>0))throw Range{};
 double ar=magnitude(rr),ai=magnitude(ri);squared=add_square(squared,ar==0?0:up(ar/roots[i]));squared=add_square(squared,ai==0?0:up(ai/roots[i]));}
 r.residual_weighted_upper=sqrt_upper(squared);r.field_weighted_error_upper=r.residual_weighted_upper==0?0:up(r.residual_weighted_upper/r.singular_value_lower);std::vector<double> bound(n);
 for(std::size_t i=0;i<n;++i)bound[i]=r.field_weighted_error_upper==0?0:up(r.field_weighted_error_upper/roots[i]);
 r.field=std::move(field);r.component_error_upper=std::move(bound);r.status=GraphHarmonicStatus::Certified;
 }catch(Budget&){r.status=GraphHarmonicStatus::WorkBudget;}catch(Range&){r.status=GraphHarmonicStatus::ArithmeticRange;}catch(const std::overflow_error&){r.status=GraphHarmonicStatus::ArithmeticRange;}return r;
}
}
