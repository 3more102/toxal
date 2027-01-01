#include "toxal/linalg/passive_graph_kron.hpp"
#include <cmath>
#include <map>
#include <stdexcept>
#include <limits>
#include <algorithm>
namespace toxal::linalg {
namespace {
bool representable(long double x) { return std::isfinite(x)&&std::isfinite(static_cast<double>(x))&&(x==0||static_cast<double>(x)!=0); }
}
KronResult reduce_passive_graph(std::span<const double> sink,std::span<const PassiveGraphLink> links,
 std::span<const double> source,std::span<const std::size_t> retained,const KronOptions& opt) {
 const auto n=sink.size();
 if(!n||source.size()!=n)throw std::invalid_argument("invalid Kron graph dimensions");
 std::vector<bool> keep(n),live(n,true),seen(n);
 for(auto i:retained){if(i>=n||keep[i])throw std::invalid_argument("invalid retained index");keep[i]=true;}
 for(std::size_t i=0;i<n;++i)if(!std::isfinite(sink[i])||sink[i]<0||!std::isfinite(source[i]))throw std::invalid_argument("invalid sink/source");
 for(auto e:links)if(e.a>=n||e.b>=n||e.a==e.b||!std::isfinite(e.conductance)||e.conductance<=0)throw std::invalid_argument("invalid link");
 KronResult result; result.original_nodes=n;
 std::size_t work=0,edges=0,peak=0;
 auto fail=[&](KronStatus s){KronResult r;r.status=s;r.original_nodes=n;r.work=work;r.peak_edges=peak;return r;};
 auto spend=[&](std::size_t a){if(a>opt.maximum_work-work)return false;work+=a;return true;};
 if(!spend(n)||!spend(links.size()))return fail(KronStatus::WorkBudget);
 std::vector<std::map<std::size_t,long double>> adj(n);
 std::vector<long double> s(sink.begin(),sink.end()),q(source.begin(),source.end());
 for(auto e:links){auto& g=adj[e.a];auto p=g.find(e.b);if(p==g.end()){
   if(edges==opt.maximum_edges)return fail(KronStatus::FillBudget);
   ++edges;peak=std::max(peak,edges);}
  long double v=g[e.b]+e.conductance;if(!std::isfinite(v))return fail(KronStatus::Unrepresentable);
  g[e.b]=v;adj[e.b][e.a]=v;
 }
 for(std::size_t i=0;i<n;++i)if(!seen[i]){
  bool grounded=false;std::vector<std::size_t> stack{i};seen[i]=true;
  while(!stack.empty()){auto j=stack.back();stack.pop_back();grounded|=s[j]>0;
    if(!spend(adj[j].size()))return fail(KronStatus::WorkBudget);
    for(auto [k,g]:adj[j])if(!seen[k]){seen[k]=true;stack.push_back(k);}
  }
  if(!grounded)return fail(KronStatus::Ungrounded);
 }
 for(std::size_t count=retained.size();count<n;++count){
  if(!spend(n))return fail(KronStatus::WorkBudget);
  std::size_t u=n;
  for(std::size_t i=0;i<n;++i)if(live[i]&&!keep[i]&&(u==n||adj[i].size()<adj[u].size()))u=i;
  const auto d=adj[u].size();
  if(!spend(d))return fail(KronStatus::WorkBudget);
  long double pivot=s[u];for(auto [i,g]:adj[u])pivot+=g;
  if(!(pivot>0)||!std::isfinite(pivot))return fail(KronStatus::Unrepresentable);
  KronElimination step;step.node=u;step.pivot=pivot;step.offset=q[u]/pivot;
  if(!std::isfinite(step.offset)||(q[u]!=0&&step.offset==0))return fail(KronStatus::Unrepresentable);
  for(auto [i,g]:adj[u]){
   auto w=g/pivot;if(!(w>0)||!std::isfinite(w))return fail(KronStatus::Unrepresentable);
   step.weights.emplace_back(i,w);auto ds=w*s[u],dq=w*q[u];
   if((s[u]>0&&ds==0)||(q[u]!=0&&dq==0))return fail(KronStatus::Unrepresentable);
   s[i]+=ds;q[i]+=dq;if(!std::isfinite(s[i])||!std::isfinite(q[i]))return fail(KronStatus::Unrepresentable);
   adj[i].erase(u);--edges;
  }
  for(auto it=adj[u].begin();it!=adj[u].end();++it){
   auto j=it;++j;for(;j!=adj[u].end();++j){
    if(!spend(1))return fail(KronStatus::WorkBudget);
    auto a=it->first,b=j->first;auto dg=(it->second/pivot)*j->second;
    if(!(dg>0)||!std::isfinite(dg))return fail(KronStatus::Unrepresentable);
    if(!adj[a].contains(b)){if(edges==opt.maximum_edges)return fail(KronStatus::FillBudget);
   ++edges;peak=std::max(peak,edges);}
    auto v=adj[a][b]+dg;if(!std::isfinite(v))return fail(KronStatus::Unrepresentable);
    adj[a][b]=v;adj[b][a]=v;
   }
  }
  adj[u].clear();live[u]=false;result.reverse_recipe.push_back(std::move(step));
 }
 result.retained.assign(retained.begin(),retained.end());
 std::vector<std::size_t> index(n,n);for(std::size_t j=0;j<retained.size();++j)index[retained[j]]=j;
 for(auto i:retained){
  if(!representable(s[i])||!representable(q[i]))return fail(KronStatus::Unrepresentable);
  result.sink.push_back(static_cast<double>(s[i]));result.source.push_back(static_cast<double>(q[i]));
  for(auto [j,g]:adj[i])if(index[i]<index[j]){
    if(!representable(g))return fail(KronStatus::Unrepresentable);
    result.links.push_back({index[i],index[j],static_cast<double>(g)});
  }
 }
 result.status=KronStatus::Reduced;result.work=work;result.peak_edges=peak;
 return result;
}
std::vector<double> reconstruct_passive_graph(const KronResult& r,std::span<const double> retained_field){
 if(r.status!=KronStatus::Reduced||retained_field.size()!=r.retained.size()||r.retained.size()+r.reverse_recipe.size()!=r.original_nodes)
  throw std::invalid_argument("invalid Kron reconstruction");
 std::vector<long double> values(r.original_nodes);
 std::vector<bool> assigned(r.original_nodes);
 for(std::size_t j=0;j<r.retained.size();++j){auto i=r.retained[j];if(i>=values.size()||assigned[i]||!std::isfinite(retained_field[j]))throw std::invalid_argument("invalid retained field");values[i]=retained_field[j];assigned[i]=true;}
 for(auto it=r.reverse_recipe.rbegin();it!=r.reverse_recipe.rend();++it){
  auto i=it->node;if(i>=values.size()||assigned[i])throw std::invalid_argument("invalid elimination recipe");
  auto v=it->offset;for(auto [j,w]:it->weights){if(j>=values.size()||!assigned[j]||!(w>0)||!std::isfinite(w))throw std::invalid_argument("invalid elimination weight");v+=w*values[j];}
  if(!representable(v))throw std::overflow_error("Kron reconstruction not representable");
  values[i]=v;assigned[i]=true;
 }
 return std::vector<double>(values.begin(),values.end());
}
}
