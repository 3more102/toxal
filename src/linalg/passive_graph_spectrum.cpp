#include "toxal/linalg/passive_graph_spectrum.hpp"
#include <algorithm>
#include <cmath>
#include <cfenv>
#include <limits>
#include <numeric>
#include <stdexcept>
namespace toxal::linalg {namespace {
struct Range{};struct Budget{};
struct I{double l{},h{};};
constexpr double inf=std::numeric_limits<double>::infinity();
I outward(double l,double h){if(!std::isfinite(l)||!std::isfinite(h))throw Range{}; l=std::nextafter(l,-inf);h=std::nextafter(h,inf);if(!std::isfinite(l)||!std::isfinite(h))throw Range{};return {l,h};}
I p(double x){return {x,x};} bool zero(I x){return x.l==0&&x.h==0;}
I neg(I x){return {-x.h,-x.l};}
I add(I a,I b){if(zero(a))return b;if(zero(b))return a;return outward(a.l+b.l,a.h+b.h);}
I sub(I a,I b){return add(a,neg(b));}
I mul(I a,I b){if(zero(a)||zero(b))return {};double z[]={a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h};return outward(*std::min_element(z,z+4),*std::max_element(z,z+4));}
I sq(I a){if(zero(a))return {};double l=a.l*a.l,h=a.h*a.h;auto b=outward((a.l<=0&&a.h>=0)?0:std::min(l,h),std::max(l,h));b.l=std::max(0.,b.l);return b;}
bool sign(I a){return a.l>0||a.h<0;}
I div(I a,I b){if(!sign(b))throw Range{};if(zero(a))return {};return mul(a,outward(1/b.h,1/b.l));}
void validate(std::span<const double>c,std::span<const double>s,std::span<const PassiveGraphLink>e,const GraphSpectrumOptions&o){
 if(c.empty()||c.size()!=s.size()||!std::isfinite(o.absolute_tolerance)||o.absolute_tolerance<0||!std::isfinite(o.relative_tolerance)||o.relative_tolerance<0)throw std::invalid_argument("graph spectrum dimensions/tolerance");
 for(std::size_t i=0;i<c.size();++i)if(!std::isfinite(c[i])||c[i]<=0||!std::isfinite(s[i])||s[i]<0)throw std::invalid_argument("graph spectrum material");
 for(auto l:e)if(l.a>=c.size()||l.b>=c.size()||l.a==l.b||!std::isfinite(l.conductance)||l.conductance<=0)throw std::invalid_argument("graph spectrum link");
}
void charge(std::size_t& w,std::size_t max,std::size_t delta=1){if(delta>max-w)throw Budget{};w+=delta;}
}
GraphInertiaResult certify_graph_inertia(std::span<const double>c,std::span<const double>s,std::span<const PassiveGraphLink>e,double shift,const GraphSpectrumOptions&o){
 validate(c,s,e,o);if(!std::isfinite(shift))throw std::invalid_argument("graph inertia shift");GraphInertiaResult r;std::size_t n=c.size();
 if(!std::numeric_limits<double>::is_iec559||std::fegetround()!=FE_TONEAREST){r.status=GraphSpectrumStatus::ArithmeticRange;return r;}
 try{
 if(n>o.maximum_nodes||n>o.maximum_work/n)throw Budget{};
 charge(r.work,o.maximum_work,n*n);
 std::vector<I>a(n*n);std::vector<std::size_t>ids(n);std::iota(ids.begin(),ids.end(),0);
 auto A=[&](std::size_t i,std::size_t j)->I&{return a[i*n+j];};
 for(std::size_t i=0;i<n;++i)A(i,i)=sub(p(s[i]),mul(p(shift),p(c[i])));
 for(auto l:e){charge(r.work,o.maximum_work);A(l.a,l.a)=add(A(l.a,l.a),p(l.conductance));A(l.b,l.b)=add(A(l.b,l.b),p(l.conductance));A(l.a,l.b)=A(l.b,l.a)=sub(A(l.a,l.b),p(l.conductance));}
 auto swap=[&](std::size_t i,std::size_t j){if(i==j)return;for(std::size_t t=0;t<n;++t){std::swap(A(i,t),A(j,t));}for(std::size_t t=0;t<n;++t){std::swap(A(t,i),A(t,j));}std::swap(ids[i],ids[j]);};
 for(std::size_t k=0;k<n;){
 std::size_t best=n;double quality=0;for(std::size_t i=k;i<n;++i){charge(r.work,o.maximum_work);I d=A(i,i);double q=d.l>0?d.l:(d.h<0?-d.h:0);if(q>quality){quality=q;best=i;}}
 if(best!=n){swap(best,k);I d=A(k,k);bool negative=d.h<0;r.pivots.push_back({ids[k],0,false,negative});if(negative)++r.negative;else ++r.positive;
 for(std::size_t i=k+1;i<n;++i){I u=div(A(i,k),d);for(std::size_t j=i;j<n;++j){charge(r.work,o.maximum_work);A(i,j)=A(j,i)=sub(A(i,j),mul(u,A(j,k)));}}++k;continue;}
 // If no diagonal interval separates zero, a certified negative 2x2
 // determinant gives one positive and one negative direction by congruence.
 std::size_t pi=n,pj=n;double qbest=0;for(std::size_t i=k;i<n;++i)for(std::size_t j=i+1;j<n;++j){charge(r.work,o.maximum_work);I det=sub(mul(A(i,i),A(j,j)),sq(A(i,j)));if(det.h<0&&-det.h>qbest){qbest=-det.h;pi=i;pj=j;}}
 if(pi==n){r.status=GraphSpectrumStatus::Indeterminate;return r;}
 swap(pi,k);swap(pj,k+1);I aa=A(k,k),bb=A(k,k+1),dd=A(k+1,k+1),det=sub(mul(aa,dd),sq(bb));
 r.pivots.push_back({ids[k],ids[k+1],true,false});++r.negative;++r.positive;
 for(std::size_t i=k+2;i<n;++i){I x=A(i,k),y=A(i,k+1);I u=div(sub(mul(dd,x),mul(bb,y)),det),v=div(sub(mul(aa,y),mul(bb,x)),det);
 for(std::size_t j=i;j<n;++j){charge(r.work,o.maximum_work);A(i,j)=A(j,i)=sub(A(i,j),add(mul(u,A(j,k)),mul(v,A(j,k+1))));}}k+=2;
 }
 r.status=GraphSpectrumStatus::Certified;
 }catch(Budget&){r.status=GraphSpectrumStatus::WorkBudget;}catch(Range&){r.status=GraphSpectrumStatus::ArithmeticRange;}return r;
}
GraphSpectrumResult enclose_graph_eigenvalue(std::span<const double>c,std::span<const double>s,std::span<const PassiveGraphLink>e,std::size_t index,const GraphSpectrumOptions&o){
 validate(c,s,e,o);if(index>=c.size())throw std::invalid_argument("graph eigenvalue index");GraphSpectrumResult r;
 if(!std::numeric_limits<double>::is_iec559||std::fegetround()!=FE_TONEAREST){r.status=GraphSpectrumStatus::ArithmeticRange;return r;}
 try{if(c.size()>o.maximum_nodes)throw Budget{};charge(r.work,o.maximum_work,c.size());std::vector<I> rows(c.size());for(std::size_t i=0;i<c.size();++i)rows[i]=p(s[i]);
 for(auto l:e){charge(r.work,o.maximum_work);I g=mul(p(2),p(l.conductance));rows[l.a]=add(rows[l.a],g);rows[l.b]=add(rows[l.b],g);}
 for(std::size_t i=0;i<c.size();++i)r.upper=std::max(r.upper,div(rows[i],p(c[i])).h);
 }catch(Budget&){r.status=GraphSpectrumStatus::WorkBudget;return r;}catch(Range&){r.status=GraphSpectrumStatus::ArithmeticRange;return r;}
 r.status=GraphSpectrumStatus::WideCertified; // PSD + Gershgorin interval valid
 for(std::size_t i=0;i<o.maximum_iterations;++i){if(r.upper-r.lower<=std::max(o.absolute_tolerance,o.relative_tolerance*r.upper)){r.status=GraphSpectrumStatus::Certified;return r;}
 bool progressed=false;double mid=std::midpoint(r.lower,r.upper);double probes[]={mid,std::midpoint(r.lower,mid),std::midpoint(mid,r.upper)};
 for(double t:probes){if(t<=r.lower||t>=r.upper)continue;auto z=o;z.maximum_work=o.maximum_work-r.work;auto in=certify_graph_inertia(c,s,e,t,z);r.work+=in.work;auto st=in.status;auto below=in.negative;r.probes.push_back({t,std::move(in)});if(st==GraphSpectrumStatus::WorkBudget)return r;if(st!=GraphSpectrumStatus::Certified)continue;if(below>index)r.upper=t;else r.lower=t;progressed=true;break;}
 if(!progressed)return r;
 }
 if(r.upper-r.lower<=std::max(o.absolute_tolerance,o.relative_tolerance*r.upper))r.status=GraphSpectrumStatus::Certified;
 return r;
}
}
