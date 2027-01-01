#include "toxal/linalg/passive_graph_harmonic_goal.hpp"
#include "csr_exact_dot.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace toxal::linalg {namespace {
using Acc=detail::ExactAccumulator;using I=RelaxationInterval;
struct Range{};constexpr double inf=std::numeric_limits<double>::infinity();
double up(double x){if(!std::isfinite(x))throw Range{};x=std::nextafter(x,inf);if(!std::isfinite(x))throw Range{};return x;}
double dn(double x){if(!std::isfinite(x))throw Range{};x=std::nextafter(x,-inf);if(!std::isfinite(x))throw Range{};return x;}
I exact_out(Acc p,Acc n){double v=detail::round_exact_difference(p,n);if(!std::isfinite(v))throw Range{};detail::add_exact_product(p,n,-1,v);auto k=detail::differing_limb_end(p,n);if(!k)return {v,v};return p[k-1]>n[k-1]?I{v,up(v)}:I{dn(v),v};}
I neg(I x){return {-x.upper,-x.lower};}
bool zero(I x){return x.lower==0&&x.upper==0;}
I add(I a,I b){if(zero(a))return b;if(zero(b))return a;return {dn(a.lower+b.lower),up(a.upper+b.upper)};}
I mul(I a,I b){if(zero(a)||zero(b))return {};double z[]={a.lower*b.lower,a.lower*b.upper,a.upper*b.lower,a.upper*b.upper};return {dn(*std::min_element(z,z+4)),up(*std::max_element(z,z+4))};}
double prod(double a,double b){return a==0||b==0?0:up(a*b);}
double plus(double a,double b){return a==0?b:b==0?a:up(a+b);}
I expand(I a,double e){if(e==0)return a;return {dn(a.lower-e),up(a.upper+e)};}
I intersect(I a,I b){I z{std::max(a.lower,b.lower),std::min(a.upper,b.upper)};if(z.lower>z.upper)throw Range{};return z;}
HarmonicGoalRectangle exact_goal(std::span<const std::complex<double>>g,std::span<const std::complex<double>>z){Acc pr{},nr{},pi{},ni{};for(std::size_t i=0;i<g.size();++i){detail::add_exact_product(pr,nr,g[i].real(),z[i].real());detail::add_exact_product(pr,nr,g[i].imag(),z[i].imag());detail::add_exact_product(pi,ni,g[i].real(),z[i].imag());detail::add_exact_product(pi,ni,-g[i].imag(),z[i].real());}return {exact_out(pr,nr),exact_out(pi,ni)};}
}
HarmonicGoalResult certify_graph_harmonic_goal(std::span<const double>c,std::span<const double>s,std::span<const PassiveGraphLink>e,std::span<const std::complex<double>>f,double w,std::span<const std::complex<double>>g,const GraphHarmonicOptions&o){
 if(g.size()!=c.size())throw std::invalid_argument("harmonic goal dimensions");
 for(auto v:g)if(!std::isfinite(v.real())||!std::isfinite(v.imag()))throw std::invalid_argument("harmonic goal nonfinite");
 HarmonicGoalResult r;r.primal=solve_graph_harmonic(c,s,e,f,w,o);if(r.primal.status!=GraphHarmonicStatus::Certified)return r;
 r.adjoint=solve_graph_harmonic(c,s,e,g,-w,o);if(r.adjoint.status!=GraphHarmonicStatus::Certified){r.status=HarmonicGoalStatus::AdjointUnavailable;return r;}
 try{
 auto n=c.size();std::vector<std::vector<std::size_t>>adj(n);for(std::size_t k=0;k<e.size();++k){adj[e[k].a].push_back(k);adj[e[k].b].push_back(k);}
 auto const&z=r.primal.field;auto const&y=r.adjoint.field;double norm2=0;I cr{},ci{};
 for(std::size_t i=0;i<n;++i){
  double root=std::max(0.,dn(std::sqrt(c[i])));if(!(root>0))throw Range{};double re=std::abs(g[i].real()),im=std::abs(g[i].imag());if(re!=0)re=up(re/root);if(im!=0)im=up(im/root);norm2=plus(norm2,plus(prod(re,re),prod(im,im)));
  Acc pr{},nr{},pi{},ni{};detail::add_exact_product(pr,nr,f[i].real(),1);detail::add_exact_product(pi,ni,f[i].imag(),1);detail::add_exact_product(pr,nr,-s[i],z[i].real());detail::add_exact_product(pi,ni,-s[i],z[i].imag());
  for(auto k:adj[i]){auto l=e[k];auto j=l.a==i?l.b:l.a;detail::add_exact_product(pr,nr,-l.conductance,z[i].real());detail::add_exact_product(pr,nr,l.conductance,z[j].real());detail::add_exact_product(pi,ni,-l.conductance,z[i].imag());detail::add_exact_product(pi,ni,l.conductance,z[j].imag());}
  I wc=mul({w,w},{c[i],c[i]});I rr=add(exact_out(pr,nr),mul(wc,{z[i].imag(),z[i].imag()}));I ri=add(exact_out(pi,ni),mul(wc,{-z[i].real(),-z[i].real()}));
  I yr{y[i].real(),y[i].real()},yi{y[i].imag(),y[i].imag()};cr=add(cr,add(mul(yr,rr),mul(yi,ri)));ci=add(ci,add(mul(yr,ri),neg(mul(yi,rr))));
 }
 r.primal_center=exact_goal(g,z);r.dual_correction={cr,ci};double norm=norm2==0?0:up(std::sqrt(norm2));r.direct_error_upper=prod(norm,r.primal.field_weighted_error_upper);
 r.correction_remainder_upper=prod(r.adjoint.field_weighted_error_upper,r.primal.residual_weighted_upper);
 r.direct={expand(r.primal_center.real,r.direct_error_upper),expand(r.primal_center.imag,r.direct_error_upper)};
 r.corrected={expand(add(r.primal_center.real,cr),r.correction_remainder_upper),expand(add(r.primal_center.imag,ci),r.correction_remainder_upper)};
 r.intersection={intersect(r.direct.real,r.corrected.real),intersect(r.direct.imag,r.corrected.imag)};r.status=HarmonicGoalStatus::Certified;
 }catch(Range&){r.status=HarmonicGoalStatus::ArithmeticRange;}catch(const std::overflow_error&){r.status=HarmonicGoalStatus::ArithmeticRange;}return r;
}
}
