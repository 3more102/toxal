#include "toxal/linalg/passive_graph_identification.hpp"
#include "csr_exact_dot.hpp"
#include <cmath>
#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <cstdint>
namespace toxal::linalg {
namespace {
using U=std::uint64_t;
U mul(U a,U b,U p){return a*b%p;}
U powmod(U a,U e,U p){U r=1;while(e){if(e&1)r=mul(r,a,p);a=mul(a,a,p);e>>=1;}return r;}
U dyad(double v,U p){auto a=detail::decode_finite_binary64(v);if(!a.significand)return 0;
 U b=a.exponent>=0?powmod(2,(U)a.exponent,p):powmod((p+1)/2,(U)(-a.exponent),p);
 U r=mul(a.significand%p,b,p);return a.negative&&r?p-r:r;}
bool charge(std::size_t& used,std::size_t budget,std::size_t a,std::size_t b=1){
 if(a&&b>(budget-used)/a)return false;
 used+=a*b;return true;
}
std::size_t modrank(std::vector<U>&a,std::size_t m,std::size_t n,U p,std::size_t&work,std::size_t budget,bool& exhausted){
 std::size_t r=0;
 for(std::size_t j=0;j<n&&r<m;++j){
  if(!charge(work,budget,m-r)){exhausted=true;return r;}
  std::size_t k=r;while(k<m&&a[k*n+j]==0)++k;if(k==m)continue;
  for(std::size_t l=j;l<n;++l)std::swap(a[r*n+l],a[k*n+l]);
  auto inv=powmod(a[r*n+j],p-2,p);
  if(!charge(work,budget,m-r,n-j)){exhausted=true;return r;}
  for(std::size_t i=r+1;i<m;++i){auto f=mul(a[i*n+j],inv,p);if(!f)continue;
   for(std::size_t l=j;l<n;++l)a[i*n+l]=(a[i*n+l]+p-mul(f,a[r*n+l],p))%p;}
  ++r;
 }
 return r;
}
}
GraphIdentificationResult identify_passive_graph(std::size_t nodes,std::span<const IdentificationEdge>edges,
 std::span<const std::size_t>sinks,std::span<const GraphSteadyObservation>observations,const GraphIdentificationOptions&o){
 if(nodes==0||observations.empty()||(edges.empty()&&sinks.empty())||!std::isfinite(o.relative_rank_tolerance)||o.relative_rank_tolerance<=0||
 !std::isfinite(o.maximum_scaled_condition)||o.maximum_scaled_condition<1||!std::isfinite(o.relative_residual_tolerance)||o.relative_residual_tolerance<0)
  throw std::invalid_argument("invalid identification options/problem");
 for(auto e:edges)if(e.a>=nodes||e.b>=nodes||e.a==e.b)throw std::invalid_argument("invalid identification edge");
 std::vector<bool>seen(nodes);for(auto i:sinks){if(i>=nodes||seen[i])throw std::invalid_argument("invalid sink index");seen[i]=true;}
 for(auto&ob:observations){if(ob.field.size()!=nodes||ob.source.size()!=nodes)throw std::invalid_argument("invalid observation size");
  for(double x:ob.field)if(!std::isfinite(x))throw std::invalid_argument("nonfinite observation field");
  for(double x:ob.source)if(!std::isfinite(x))throw std::invalid_argument("nonfinite observation source");}
 GraphIdentificationResult r;
 if(edges.size()>std::numeric_limits<std::size_t>::max()-sinks.size()||observations.size()>std::numeric_limits<std::size_t>::max()/nodes){r.status=GraphIdentificationStatus::WorkBudget;return r;}
 auto m=nodes*observations.size(),n=edges.size()+sinks.size();r.rows=m;r.columns=n;
 if(m<n)return r;
 if(m>o.maximum_entries/n){r.status=GraphIdentificationStatus::WorkBudget;return r;}
 auto fail=[&](GraphIdentificationStatus s){r.status=s;r.edge_conductance.clear();r.sink_conductance.clear();return r;};
 auto spend=[&](std::size_t a,std::size_t b=1){return charge(r.work,o.maximum_work,a,b);};
 // Exact dyadic design rank over two independent prime fields. A full
 // modular minor guarantees a nonzero rational determinant (not converse).
 for(U p:{2147483647ULL,1000000007ULL}){
  if(!spend(m,n))return fail(GraphIdentificationStatus::WorkBudget);
  std::vector<U>a(m*n);
  for(std::size_t k=0;k<observations.size();++k){auto&x=observations[k].field;auto off=k*nodes;
   std::vector<U> v(nodes);for(std::size_t i=0;i<nodes;++i)v[i]=dyad(x[i],p);
   for(std::size_t j=0;j<edges.size();++j){auto e=edges[j];auto d=(v[e.a]+p-v[e.b])%p;a[(off+e.a)*n+j]=d;a[(off+e.b)*n+j]=(p-d)%p;}
   for(std::size_t j=0;j<sinks.size();++j)a[(off+sinks[j])*n+edges.size()+j]=v[sinks[j]];
  }
  bool exhausted=false;auto rank=modrank(a,m,n,p,r.work,o.maximum_work,exhausted);
  if(exhausted)return fail(GraphIdentificationStatus::WorkBudget);
  r.modular_rank=std::max(r.modular_rank,rank);
  if(rank==n){r.rank_witness_prime=(unsigned)p;break;}
 }
 if(r.modular_rank!=n)return r;
 if(!spend(m,n))return fail(GraphIdentificationStatus::WorkBudget);
 std::vector<long double>a(m*n),b(m),col(n);long double bs=0;
 for(std::size_t k=0;k<observations.size();++k){auto&ob=observations[k];auto off=k*nodes;
  for(std::size_t i=0;i<nodes;++i){b[off+i]=ob.source[i];bs=std::max(bs,std::abs(b[off+i]));}
  for(std::size_t j=0;j<edges.size();++j){auto e=edges[j];auto d=(long double)ob.field[e.a]-ob.field[e.b];if(!std::isfinite(d))return fail(GraphIdentificationStatus::Unrepresentable);a[(off+e.a)*n+j]=d;a[(off+e.b)*n+j]=-d;}
  for(std::size_t j=0;j<sinks.size();++j)a[(off+sinks[j])*n+edges.size()+j]=ob.field[sinks[j]];
 }
 if(bs==0)bs=1;
 for(auto&v:b)v/=bs;
 for(std::size_t j=0;j<n;++j){for(std::size_t i=0;i<m;++i)col[j]=std::max(col[j],std::abs(a[i*n+j]));
  if(!(col[j]>0))return fail(GraphIdentificationStatus::NumericallyIllConditioned);
  for(std::size_t i=0;i<m;++i)a[i*n+j]/=col[j];}
 std::vector<std::size_t> perm(n);std::iota(perm.begin(),perm.end(),0);
 std::vector<long double>h(m);long double first=0;
 // Column-pivoted Householder QR, exact modular rank already certified.
 for(std::size_t k=0;k<n;++k){
  if(!spend(m-k,n-k)||!spend(m-k,n-k)||!spend(m-k))return fail(GraphIdentificationStatus::WorkBudget);
  std::size_t pivot=k;long double norm=0;
  for(std::size_t j=k;j<n;++j){long double v=0;for(std::size_t i=k;i<m;++i)v=std::hypot(v,a[i*n+j]);if(v>norm){norm=v;pivot=j;}}
  if(k==0)first=norm;
  if(!(norm>o.relative_rank_tolerance*first)||!std::isfinite(norm))return fail(GraphIdentificationStatus::NumericallyIllConditioned);
  ++r.numerical_rank;
  if(pivot!=k){for(std::size_t i=0;i<m;++i)std::swap(a[i*n+k],a[i*n+pivot]);std::swap(perm[k],perm[pivot]);}
  long double alpha=std::copysign(norm,-a[k*n+k]);h[k]=a[k*n+k]-alpha;
  for(std::size_t i=k+1;i<m;++i)h[i]=a[i*n+k];
  long double hn=0;for(std::size_t i=k;i<m;++i)hn=std::hypot(hn,h[i]);
  for(std::size_t i=k;i<m;++i)h[i]/=hn;
  for(std::size_t j=k+1;j<n;++j){long double d=0;for(std::size_t i=k;i<m;++i)d+=h[i]*a[i*n+j];for(std::size_t i=k;i<m;++i)a[i*n+j]-=2*h[i]*d;}
  long double d=0;for(std::size_t i=k;i<m;++i)d+=h[i]*b[i];for(std::size_t i=k;i<m;++i)b[i]-=2*h[i]*d;
  a[k*n+k]=alpha;for(std::size_t i=k+1;i<m;++i)a[i*n+k]=0;
 }
 auto triangular=[&](std::vector<long double>x){for(std::size_t i=n;i-->0;){for(std::size_t j=i+1;j<n;++j)x[i]-=a[i*n+j]*x[j];x[i]/=a[i*n+i];}return x;};
 // Observed infinity-norm condition of normalized R (not a rigorous bound).
 long double rn=0;std::vector<long double>invrows(n);
 for(std::size_t i=0;i<n;++i){long double sum=0;for(std::size_t j=i;j<n;++j)sum+=std::abs(a[i*n+j]);rn=std::max(rn,sum);}
 for(std::size_t j=0;j<n;++j){if(!spend(n,n))return fail(GraphIdentificationStatus::WorkBudget);
  std::vector<long double>unit(n);unit[j]=1;auto v=triangular(std::move(unit));for(std::size_t i=0;i<n;++i)invrows[i]+=std::abs(v[i]);}
 long double cond=rn * (*std::max_element(invrows.begin(),invrows.end()));r.scaled_triangular_condition=(double)cond;
 if(!std::isfinite(cond)||cond>o.maximum_scaled_condition)return fail(GraphIdentificationStatus::NumericallyIllConditioned);
 auto t=triangular(std::vector<long double>(b.begin(),b.begin()+n));std::vector<double>theta(n);
 for(std::size_t j=0;j<n;++j){auto p=perm[j];auto v=(t[j]*bs)/col[p];theta[p]=(double)v;
  if(!std::isfinite(v)||!std::isfinite(theta[p])||(v!=0&&theta[p]==0))return fail(GraphIdentificationStatus::Unrepresentable);}
 if(!spend(m,n))return fail(GraphIdentificationStatus::WorkBudget);
 long double rr=0;
 for(auto&ob:observations){std::vector<long double>res(nodes),den(nodes);
  for(std::size_t i=0;i<nodes;++i){res[i]=-ob.source[i];den[i]=std::abs((long double)ob.source[i]);}
  for(std::size_t j=0;j<edges.size();++j){auto e=edges[j];auto v=(long double)theta[j]*((long double)ob.field[e.a]-ob.field[e.b]);res[e.a]+=v;res[e.b]-=v;den[e.a]+=std::abs(v);den[e.b]+=std::abs(v);}
  for(std::size_t j=0;j<sinks.size();++j){auto i=sinks[j];auto v=(long double)theta[edges.size()+j]*ob.field[i];res[i]+=v;den[i]+=std::abs(v);}
  for(std::size_t i=0;i<nodes;++i){if(!std::isfinite(res[i])||!std::isfinite(den[i]))return fail(GraphIdentificationStatus::Unrepresentable);
   if(den[i]>0)rr=std::max(rr,std::abs(res[i])/den[i]);else if(res[i]!=0)return fail(GraphIdentificationStatus::Unrepresentable);}
 }
 r.relative_residual=(double)rr;
 if(rr>o.relative_residual_tolerance)return fail(GraphIdentificationStatus::ResidualRejected);
 for(auto v:theta)if(v<0)return fail(GraphIdentificationStatus::Nonpassive);
 r.edge_conductance.assign(theta.begin(),theta.begin()+edges.size());r.sink_conductance.assign(theta.begin()+edges.size(),theta.end());r.status=GraphIdentificationStatus::Available;return r;
}
}
